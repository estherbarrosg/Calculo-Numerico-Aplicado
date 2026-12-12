# PPC2 - Método de Bairstow e Fractal de Bairstow

> Programa para Casa #2 (PPC2) de Cálculo Numérico Aplicado (ENM0227, UnB, 2026/2), prof. Rafael Gabler Gontijo. A Atividade para Casa correspondente (APC2, do polinômio característico do sistema massa-mola-amortecedor) está em [`docs/APC2_Esther_Barros_Gomes.pdf`](docs/APC2_Esther_Barros_Gomes.pdf).

## 1. Resumo operacional

O método de Bairstow encontra **todas as raízes, reais e complexas**, de um polinômio de grau arbitrário com coeficientes reais. Ele procura fatores quadráticos $`x^2 - rx - s`$ do polinômio, o que permite achar raízes complexas conjugadas usando só aritmética real, e depois "descasca" o polinômio (deflação) até restar grau 1 ou 2.

O programa:

1. implementa o método para grau arbitrário (itens 1 e 2: validação em graus de 1 a 7, incluindo o polinômio de 7ª ordem com raízes conhecidas);
2. estuda a convergência para diferentes aproximações iniciais $`(r_0, s_0)`$ (item 3);
3. calcula os **autovalores do sistema massa-mola-amortecedor da APC2** e os interpreta fisicamente (itens 4 e 5);
4. varre o plano $`(r_0, s_0)`$ e desenha o **fractal de Bairstow** (itens 6 e 7).

Sistema físico estudado (APC2), com $`N = 2`$ graus de liberdade:

| Grandeza | Valores |
|---|---|
| Massas | $`m_1 = m_2 = 1`$ |
| Amortecimentos | $`c_1 = 3`$ (parede-massa 1), $`c_2 = 1`$ (massa 1-massa 2), $`c_3 = 0`$ |
| Rigidezes | $`k_1 = 15`$ (parede-massa 1), $`k_2 = 5`$ (massa 1-massa 2), $`k_3 = 0`$ |
| Polinômio característico | $`P(\lambda) = \lambda^4 + 5\lambda^3 + 28\lambda^2 + 30\lambda + 75`$ |

## 2. Fundamentação matemática

### 2.1 Do sistema físico ao polinômio

![Esquema do sistema massa-mola-amortecedor de dois graus de liberdade](docs/esquema_massa_mola.png)

*Figura 1: sistema massa-mola-amortecedor de dois graus de liberdade (as matrizes $`M`$, $`C`$ e $`K`$ abaixo) e o polinômio característico cujas raízes o método de Bairstow calcula.*

Para $`M\ddot{x} + C\dot{x} + Kx = 0`$, a solução $`x(t) = \varphi e^{\lambda t}`$ leva a $`(\lambda^2 M + \lambda C + K)\varphi = 0`$. Uma solução não nula só existe se

```math
\det(\lambda^2 M + \lambda C + K) = 0,
```

um polinômio de ordem $`2N`$ em $`\lambda`$. Com os dados acima,

```math
M = \begin{bmatrix}1 & 0\\0 & 1\end{bmatrix}, \quad C = \begin{bmatrix}4 & -1\\-1 & 1\end{bmatrix}, \quad K = \begin{bmatrix}20 & -5\\-5 & 5\end{bmatrix}, \quad (\lambda^2 + 4\lambda + 20)(\lambda^2 + \lambda + 5) - (\lambda + 5)^2 = 0,
```

que resulta em $`P(\lambda) = \lambda^4 + 5\lambda^3 + 28\lambda^2 + 30\lambda + 75`$. O programa refaz essa expansão a partir de $`M`$, $`C`$ e $`K`$ (multiplicando polinômios) e confere que coincide com o da APC2.

Cada raiz $`\lambda = \alpha \pm \beta i`$ tem significado físico: $`\alpha < 0`$ indica decaimento (sistema estável) e $`\beta`$ é a frequência de oscilação amortecida (modo oscilatório).

### 2.2 O método de Bairstow

Dividir o polinômio $`f_n(x) = a_0 + a_1 x + \dots + a_n x^n`$ por um fator quadrático $`x^2 - rx - s`$ dá um quociente de grau $`n - 2`$ e um resto de grau 1, $`R(x) = b_0 + b_1(x - r)`$. Os coeficientes saem da divisão sintética (enunciado, eq. 13):

```math
b_n = a_n, \qquad b_{n-1} = a_{n-1} + r\,b_n, \qquad b_i = a_i + r\,b_{i+1} + s\,b_{i+2}, \quad i = n-2, \dots, 0 .
```

Se $`b_0 = b_1 = 0`$, o fator é exato. Para achar o par $`(r, s)`$ que anula o resto, aplica-se o **método de Newton em duas variáveis**: expandindo $`b_0`$ e $`b_1`$ em série de Taylor em torno de $`(r, s)`$ e igualando a zero, obtém-se o sistema (eq. 15)

```math
\frac{\partial b_1}{\partial r}\Delta r + \frac{\partial b_1}{\partial s}\Delta s = -b_1, \qquad \frac{\partial b_0}{\partial r}\Delta r + \frac{\partial b_0}{\partial s}\Delta s = -b_0 .
```

Bairstow mostrou que as derivadas parciais saem de uma segunda divisão sintética sobre os próprios $`b_i`$ (eqs. 16 e 17):

```math
c_n = b_n, \qquad c_{n-1} = b_{n-1} + r\,c_n, \qquad c_i = b_i + r\,c_{i+1} + s\,c_{i+2}, \quad i = n-2, \dots, 1,
```

com $`c_1 = \partial b_0/\partial r`$, $`c_2 = \partial b_0/\partial s = \partial b_1/\partial r`$ e $`c_3 = \partial b_1/\partial s`$. O sistema 2x2 se resolve pela regra de Cramer:

```math
\Delta r = \frac{-b_0 c_3 + b_1 c_2}{c_1 c_3 - c_2^2}, \qquad \Delta s = \frac{-c_1 b_1 + c_2 b_0}{c_1 c_3 - c_2^2},
```

e a atualização é $`r \leftarrow r + \Delta r`$, $`s \leftarrow s + \Delta s`$. Convergido o par, as raízes do fator são (eq. 19)

```math
x = \frac{r \pm \sqrt{r^2 + 4s}}{2}.
```

O quociente $`b_2 + b_3 x + \dots + b_n x^{n-2}`$ substitui o polinômio original (**deflação**). Quando sobra grau 2, usa-se a fórmula quadrática direto; quando sobra grau 1, a raiz é $`-s/r`$ (no código, $`-a_0/a_1`$ do polinômio restante).

### 2.3 Relação entre $`(r, s)`$ e as grandezas físicas

Um par de autovalores conjugados $`\lambda = \alpha \pm \beta i`$ é raiz do fator $`\lambda^2 - 2\alpha\lambda + (\alpha^2 + \beta^2)`$. Comparando com $`x^2 - rx - s`$:

```math
r = 2\alpha, \qquad s = -(\alpha^2 + \beta^2) = -\lvert\lambda\rvert^2 .
```

Ou seja, **o par $`(r, s)`$ que o Bairstow encontra já é uma propriedade física do modo**: $`r = -2\zeta\omega_n`$ e $`s = -\omega_n^2`$, em que $`\omega_n = \lvert\lambda\rvert`$ é a frequência natural e $`\zeta = -\alpha/\lvert\lambda\rvert`$ a razão de amortecimento. Isso explica por que o fractal da APC2 tem só duas "bacias de atração": há dois modos, logo dois fatores quadráticos reais.

### 2.4 Fractal de Bairstow

Cada ponto $`(r_0, s_0)`$ de uma malha é usado como aproximação inicial para o primeiro fator, e se registra quantas iterações o Newton levou para convergir (ou se não convergiu). Pintar o plano por esse número dá o fractal; regiões em que o método falha ficam pretas. Como o método de Newton em duas variáveis tem bacias de atração com fronteiras complicadas, o mapa revela onde a escolha de $`(r_0, s_0)`$ importa.

## 3. Algoritmo implementado

```
bairstow(coeficientes, r0, s0, tolerância, max_iterações):
    polinômio <- coeficientes;   (r, s) <- (r0, s0);   raízes <- []
    enquanto grau(polinômio) >= 3:
        repetir até max_iterações:
            b, c <- divisão sintética de polinômio por x^2 - r x - s     (eqs. 13 e 16)
            det <- c1*c3 - c2^2
            se det = 0:  falha (sistema singular)
            dr, ds <- Cramer                                              (eq. 15)
            r <- r + dr;  s <- s + ds
            se r ou s deixou de ser finito:  falha (divergiu)
            se |dr| <= tol*max(1,|r|) e |ds| <= tol*max(1,|s|):  convergiu, sair
        se não convergiu:  devolver falha
        raízes <- raízes + raízes de x^2 - r x - s                        (eq. 19)
        polinômio <- quociente da divisão por x^2 - r x - s              (deflação)
    se grau = 2:  raízes <- raízes + raízes do polinômio restante (fórmula quadrática)
    se grau = 1:  raízes <- raízes + [-a0/a1]
    devolver raízes
```

Decisões de projeto que valem ser registradas:

- **Critério de parada misto**, $`\lvert\Delta r\rvert \le tol\cdot\max(1, \lvert r\rvert)`$ e o mesmo para $`s`$. O erro relativo puro $`\lvert\Delta r/r\rvert`$ falha quando $`r`$ se aproxima de zero, o que acontece sempre que o polinômio tem raízes simétricas ($`x`$ e $`-x`$ dão $`r = 0`$, como no polinômio de 7ª ordem).
- **Sistema singular e divergência são falhas explícitas**, sem tentar "consertar" o chute inicial dentro do método. O método devolve que não convergiu, e quem chama decide o que fazer. No mapa do fractal, essas falhas viram os pontos pretos.
- **O primeiro fator parte de $`(r_0, s_0)`$; os seguintes partem do par $`(r, s)`$ do fator anterior**, prática usual na deflação. Há uma razão concreta: no polinômio de 7ª ordem, depois de extrair o primeiro fator, o polinômio restante tem determinante **exatamente nulo** em $`(r_0, s_0) = (1, 1)`$, então reiniciar do mesmo ponto falharia.
- Um **único** método (`encontrar_fator_quadratico`) serve ao cálculo das raízes e à varredura do fractal, sem código duplicado.

## 4. Organização da pasta

```
PPC_02_Bairstow_Fractal/
├── README.md                 Este arquivo
├── main.py                   Script principal: validação, convergência, sistema da APC2, fractal (estatísticas)
├── problema_vibracao.py      Sistema massa-mola-amortecedor, polinômio característico e polinômio de validação
├── polinomios.py             Produto, soma e avaliação (Horner) de polinômios; polinômio a partir das raízes
├── metodo_bairstow.py        Método de Bairstow (um fator e todas as raízes), genérico
├── fractal_bairstow.py       Varredura do plano (r0, s0), classificação e estatísticas
├── graficos.py               Gera as figuras de outputs/ (usa matplotlib)
├── docs/
│   ├── APC2_Esther_Barros_Gomes.pdf   APC2: formulação do polinômio característico (PDF)
│   └── esquema_massa_mola.png         Esquema do problema (Figura 1 deste README)
└── outputs/
    ├── resultados.txt        Relatório completo gerado pelo main.py
    ├── fractal_apc2.png      Fractal do polinômio da APC2 (iterações), (r0, s0) em [-3, 3]^2
    ├── fractal_7a_ordem.png  Fractal do polinômio de 7a ordem
    ├── fatores_janela_ampla.png  A qual fator da APC2 cada (r0, s0) converge, em janela maior
    ├── convergencia_newton.png   Erro por iteração para vários (r0, s0)
    └── autovalores_plano.png     Autovalores do sistema no plano complexo
```

## 5. Dicionário de variáveis

### `metodo_bairstow.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `coeficientes` | polinômio $`[a_n, \dots, a_0]`$, ordem decrescente de grau | - | list de float |
| `grau` | grau $`n`$ do polinômio atual | - | int |
| `r`, `s` | parâmetros do fator quadrático $`x^2 - rx - s`$ | - | float |
| `r0`, `s0` | aproximação inicial de $`(r, s)`$ | - | float |
| `b` | $`b[k] = b_{n-k}`$ do enunciado; os $`n-1`$ primeiros são o quociente e $`b[n-1], b[n]`$ o resto | - | list de float |
| `c` | $`c[k] = c_{n-k}`$ do enunciado, derivadas parciais do resto | - | list de float |
| `resto_b0`, `resto_b1` | $`b_0 = b[n]`$ e $`b_1 = b[n-1]`$, que devem ser anulados | - | float |
| `derivada_c1`, `derivada_c2`, `derivada_c3` | $`c_1 = c[n-1]`$, $`c_2 = c[n-2]`$, $`c_3 = c[n-3]`$ | - | float |
| `determinante` | $`c_1 c_3 - c_2^2`$, determinante do sistema 2x2 | - | float |
| `delta_r`, `delta_s` | correções $`\Delta r`$ e $`\Delta s`$ | - | float |
| `tolerancia` | tolerância do critério de parada | - | float |
| `max_iteracoes` | limite de iterações por fator | - | int |
| `historico` | uma tupla por iteração: (k, $`r`$, $`s`$, $`\Delta r`$, $`\Delta s`$) | - | list de tuplas |
| `quociente` | coeficientes do polinômio deflacionado (grau $`n - 2`$) | - | list de float |
| `convergiu` | indica se o critério de parada foi atendido | - | bool |
| `raizes` | raízes encontradas (complexos; as reais têm parte imaginária nula) | - | list de complex |
| `fatores` | lista de ($`r`$, $`s`$, iterações) de cada fator extraído | - | list de tuplas |
| `polinomio_atual` | polinômio em deflação | - | list de float |
| `raiz_do_discriminante` | $`\sqrt{r^2 + 4s}`$, complexo se negativo | - | complex |

### `problema_vibracao.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `massas` | $`(m_1, m_2)`$ | kg (consistente) | tupla de float |
| `amortecimentos` | $`(c_1, c_2, c_3)`$ | N·s/m | tupla de float |
| `rigidezes` | $`(k_1, k_2, k_3)`$ | N/m | tupla de float |
| `coeficientes_apc2` | polinômio característico obtido à mão na APC2 | - | list de float |
| `raizes_validacao_7a_ordem` | raízes conhecidas do polinômio de 7ª ordem | - | list de float |
| `matriz_massa`, `matriz_amortecimento`, `matriz_rigidez` | $`M`$, $`C`$ e $`K`$ | - | list de listas |
| `a11`, `a12`, `a21`, `a22` | elementos de $`\lambda^2 M + \lambda C + K`$, polinômios de grau 2 | - | list de float |
| `autovalor` | $`\lambda`$ cujo modo se deseja | 1/s | complex |

### `polinomios.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `polinomio_a`, `polinomio_b` | polinômios operandos | - | list |
| `produto` | resultado de `multiplicar_polinomios` | - | list |
| `sinal` | $`+1`$ para somar e $`-1`$ para subtrair | - | float |
| `raizes` | raízes cujo polinômio mônico se quer | - | list de complex |
| `tolerancia_imaginaria` | parte imaginária máxima aceita nos coeficientes | - | float |
| `x`, `valor` | ponto e resultado da regra de Horner | - | float ou complex |

### `fractal_bairstow.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `limite_r`, `limite_s` | intervalos dos eixos $`r_0`$ e $`s_0`$ | - | tupla de float |
| `resolucao` | pontos por eixo | - | int |
| `valores_r`, `valores_s` | coordenadas da malha | - | list de float |
| `mapa_iteracoes` | iterações de cada ponto (`max_iteracoes + 1` se falhou) | - | list de listas de int |
| `mapa_fatores` | par $`(r, s)`$ de cada ponto, ou `None` | - | list de listas |
| `fatores_referencia` | fatores exatos do polinômio | - | list de tuplas |
| `distancia_maxima` | distância máxima para atribuir um ponto a um fator | - | float |
| `mapa_classes` | 0 = sem convergência, $`k`$ = converge ao fator $`k`$ | - | list de listas de int |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `chute_padrao` | $`(r_0, s_0) = (1, 1)`$ das análises principais | - | tupla de float |
| `tolerancia`, `max_iteracoes` | critério de parada das raízes ($`10^{-10}`$ e 100) | - | float, int |
| `polinomios_de_teste` | (nome, raízes exatas) dos polinômios de grau 1 a 7 | - | list de tuplas |
| `chutes_convergencia` | aproximações iniciais comparadas no item 3 | - | list de tuplas |
| `chute_historico` | $`(r_0, s_0)`$ cujo histórico de Newton é impresso | - | tupla |
| `resolucao_grade_7a_ordem`, `tolerancia_raiz_7a_ordem` | malha e erro aceito no teste de robustez do polinômio de 7ª ordem | - | int, float |
| `limite_plano`, `resolucao_fractal` | janela $`[-3, 3]^2`$ e pontos por eixo (200) do fractal | - | tupla, int |
| `tolerancia_fractal`, `max_iteracoes_fractal` | critério de parada do fractal ($`10^{-8}`$ e 50) | - | float, int |
| `distancia_classificacao` | tolerância para atribuir um ponto a um fator | - | float |
| `janela_ampla_r`, `janela_ampla_s` | janela maior para ver as duas bacias de atração | - | tupla de float |

`graficos.py` reaproveita essas variáveis; `CORES`, `ESPESSURA_LINHA` e `chutes_historico` definem o estilo das figuras.

## 6. Dependências e bibliotecas

- `main.py`, `problema_vibracao.py`, `polinomios.py`, `metodo_bairstow.py` e `fractal_bairstow.py`: apenas a biblioteca padrão do Python 3 (`math`, `cmath` e `os`). Nenhum pacote precisa ser instalado, e nenhuma função pronta de busca de raízes é usada.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os parâmetros físicos ficam em `problema_vibracao.py` e a configuração das análises no início de `main.py`.

**Saídas:**
- Console: polinômio característico conferido; validação em graus 1 a 7; convergência para várias aproximações iniciais; autovalores e interpretação física; estatísticas do fractal.
- `outputs/resultados.txt`: o mesmo relatório.
- `outputs/*.png`: cinco figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `PPC_02_Bairstow_Fractal`:

```bash
python main.py       # roda as análises e grava resultados.txt (~ 1 s)
python graficos.py   # gera as figuras em outputs/ (~ 5 s)
```

Também funciona a partir da raiz do repositório (`python PPC_02_Bairstow_Fractal/main.py`). Para alterar o sistema físico, edite `massas`, `amortecimentos` e `rigidezes` em `problema_vibracao.py` (e o polinômio de comparação `coeficientes_apc2`). Para tornar o fractal mais rápido ou mais fino, altere `resolucao_fractal` em `main.py`.

## 9. Resultados

### Polinômio característico e autovalores (itens 4 e 5)

O polinômio expandido pelo programa, $`[1, 5, 28, 30, 75]`$, coincide com o da APC2. Com $`(r_0, s_0) = (1, 1)`$, o método converge (7 iterações no primeiro fator; o segundo é o quadrático restante) para

| $`n`$ | $`\lambda_n`$ | $`\lvert P(\lambda_n)\rvert`$ |
|---|---|---|
| 1 | $`-2{,}151388 - 4{,}109186\,i`$ | $`6{,}4\times10^{-14}`$ |
| 2 | $`-2{,}151388 + 4{,}109186\,i`$ | $`6{,}4\times10^{-14}`$ |
| 3 | $`-0{,}348612 - 1{,}834282\,i`$ | $`1{,}8\times10^{-15}`$ |
| 4 | $`-0{,}348612 + 1{,}834282\,i`$ | $`1{,}8\times10^{-15}`$ |

Verificação pelas relações de Vieta: soma das raízes $`= -5{,}0000000000`$ (esperado $`-a_3/a_4 = -5`$) e produto $`= 75{,}0000000000`$ (esperado $`a_0/a_4 = 75`$).

| Modo | $`\alpha`$ | $`\beta`$ | $`\omega_n = \lvert\lambda\rvert`$ | $`\zeta`$ | $`\tau = 1/\lvert\alpha\rvert`$ | $`T = 2\pi/\beta`$ | $`\lvert\varphi_2/\varphi_1\rvert`$ | fase de $`\varphi_2/\varphi_1`$ |
|---|---|---|---|---|---|---|---|---|
| 1 | $`-0{,}3486`$ | $`1{,}8343`$ | $`1{,}8671`$ | $`0{,}1867`$ | $`2{,}869`$ | $`3{,}425`$ | $`3{,}303`$ | $`0°`$ |
| 2 | $`-2{,}1514`$ | $`4{,}1092`$ | $`4{,}6383`$ | $`0{,}4638`$ | $`0{,}465`$ | $`1{,}529`$ | $`0{,}303`$ | $`-180°`$ |

![Autovalores no plano complexo](outputs/autovalores_plano.png)

### Validação em graus 1 a 7 (itens 1 e 2), $`(r_0, s_0) = (1, 1)`$, tolerância $`10^{-10}`$

| Polinômio | Convergiu | Fatores | Erro máximo nas raízes |
|---|---|---|---|
| grau 1 | sim | 0 | $`0`$ |
| grau 2 (par complexo) | sim | 1 | $`0`$ |
| grau 3 | sim | 1 | $`2{,}2\times10^{-16}`$ |
| grau 4 (reais) | sim | 2 | $`1{,}1\times10^{-16}`$ |
| grau 5 (com raiz nula) | sim | 2 | $`2{,}2\times10^{-16}`$ |
| grau 6 (dois pares complexos) | sim | 3 | $`1{,}6\times10^{-16}`$ |
| grau 7 (enunciado) | sim | 3 | $`0`$ |

No polinômio de 7ª ordem, $`x^7 - 14x^5 + 49x^3 - 36x`$ (construído multiplicando $`(x - 0)(x \mp 1)(x \mp 2)(x \mp 3)`$), os fatores extraídos foram $`(r, s) = (1, 6)`$ em 2 iterações (raízes $`3`$ e $`-2`$), $`(1, 2)`$ em 7 iterações (raízes $`2`$ e $`-1`$) e $`(1, 0)`$ em 2 iterações (raízes $`1`$ e $`0`$); a raiz restante é $`-3`$.

### Convergência (item 3)

Histórico do primeiro fator com $`(r_0, s_0) = (1, 1)`$ (erro $`e_k = \max(\lvert r_k - r^*\rvert, \lvert s_k - s^*\rvert)`$):

| $`k`$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| $`e_k`$ | $`5{,}3`$ | $`1{,}0`$ | $`1{,}8\times10^{-2}`$ | $`1{,}7\times10^{-4}`$ | $`1{,}8\times10^{-9}`$ | $`1{,}1\times10^{-16}`$ |
| dígitos corretos | 0 | 0 | 1,8 | 3,8 | 8,7 | (arredondamento) |

![Convergência de Newton](outputs/convergencia_newton.png)

Primeiro fator para diferentes aproximações iniciais (polinômio da APC2):

| $`(r_0, s_0)`$ | iterações | fator encontrado $`(r, s)`$ | modo |
|---|---|---|---|
| (1, 1) | 7 | $`(-0{,}69722, -3{,}48612)`$ | 1 |
| (0, 0) | 6 | idem | 1 |
| (-1, -1) | 5 | idem | 1 |
| (3, 3) | 8 | idem | 1 |
| (-3, 3) | 6 | idem | 1 |
| (3, -3) | 7 | idem | 1 |
| (-3, -3) | 6 | idem | 1 |
| (0, -3) | 5 | idem | 1 |
| (-0,5, -3,5) | 4 | idem | 1 |
| (-4, -20) | 5 | $`(-4{,}30278, -21{,}51388)`$ | 2 |
| (-4,3, -21,5) | 3 | idem | 2 |
| (-6, -25) | 7 | idem | 2 |
| (-8, -30) | 12 | $`(-0{,}69722, -3{,}48612)`$ | 1 |

Robustez no polinômio de 7ª ordem: em uma malha $`41 \times 41`$ de $`(r_0, s_0) \in [-3, 3]^2`$, as 7 raízes foram recuperadas (erro $`\le 10^{-6}`$) em **1647 de 1681 pontos (98,0%)**.

### Fractal de Bairstow (itens 6 e 7)

Malha de $`200 \times 200`$ pontos em $`[-3, 3]^2`$, tolerância $`10^{-8}`$ e no máximo 50 iterações (mede-se só o primeiro fator):

| Polinômio | Convergiram | Iterações (média / mediana / máximo) |
|---|---|---|
| APC2 (grau 4) | 100,00% | 5,82 / 6 / 8 |
| 7ª ordem | 96,30% | 8,15 / 7 / 50 |

![Fractal de Bairstow da APC2](outputs/fractal_apc2.png)

![Fractal de Bairstow do polinômio de 7ª ordem](outputs/fractal_7a_ordem.png)

Na janela maior $`r_0 \in [-10, 5]`$, $`s_0 \in [-30, 10]`$, aparecem as duas bacias de atração da APC2: 89,57% dos pontos convergem ao fator do modo 1 e 10,43% ao do modo 2.

![Bacias de atração dos dois fatores](outputs/fatores_janela_ampla.png)

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt).

## 10. Discussão dos itens do enunciado

**Item 1: o método funciona para grau arbitrário, com raízes complexas conjugadas?**
Sim, de grau 1 a 7: graus pares e ímpares, com raízes reais, raiz nula e até dois pares complexos (tabela de validação). O tratamento de raízes complexas vem de $`\sqrt{r^2 + 4s}`$ com `cmath`: quando $`r^2 + 4s < 0`$ o fator tem raízes conjugadas, e todas as raízes são devolvidas como números complexos. A operação de achar o fator é toda em aritmética real.

**Item 2: o método recupera as raízes do polinômio de 7ª ordem?**
Sim: as raízes $`0, \pm 1, \pm 2, \pm 3`$ são recuperadas com erro de até $`10^{-16}`$ (o limite de arredondamento). O polinômio de teste foi construído multiplicando os monômios, como sugere o enunciado, e não digitado à mão.

**Item 3: como $`(r_0, s_0)`$ influencia a convergência?**
- **Velocidade:** perto de um fator exato, o método converge em 3 a 5 iterações; longe, em 6 a 8 dentro de $`[-3, 3]^2`$ (o pior caso, $`(3, 3)`$, leva 8) e 12 em $`(-8, -30)`$. Com a tolerância usada, a convergência é **quadrática** nas últimas iterações, como esperado do método de Newton: o número de dígitos corretos passa de 1,8 para 3,8 e depois para 8,7, mais ou menos dobrando a cada passo.
- **Para qual raiz converge:** o ponto inicial decide qual dos dois pares de raízes aparece primeiro. Pontos perto de $`(-4{,}3, -21{,}5)`$ levam ao modo 2; os demais, ao modo 1. O resultado final (todas as raízes) é o mesmo, só muda a ordem em que saem e o caminho. O ponto $`(-8, -30)`$ é um exemplo: está longe dos dois fatores, mas cai na bacia do modo 1.
- **Estabilidade:** dentro de $`[-3, 3]^2`$, o polinômio da APC2 converge **em 100% dos pontos**. No polinômio de 7ª ordem a situação é muito mais sensível: 3,7% dos pontos da varredura do primeiro fator não convergem em 50 iterações, e 2% das aproximações iniciais da malha $`41 \times 41`$ não recuperam as 7 raízes. Isso é coerente com a quantidade de fatores possíveis: cada par de raízes reais é um fator quadrático real, o que dá 21 fatores (contra 2 na APC2), ou seja, muito mais bacias de atração e muito mais fronteiras entre elas.
- **Caso singular:** em $`(1, 1)`$, o polinômio de 7ª ordem deflacionado tem determinante exatamente zero, e o Newton nem dá o primeiro passo. É por isso que os fatores seguintes partem do par do fator anterior (seção 3).

**Item 4: quais são os autovalores do sistema da APC2?**
$`\lambda = -0{,}3486 \pm 1{,}8343\,i`$ e $`\lambda = -2{,}1514 \pm 4{,}1092\,i`$ (tabela acima), com resíduo $`\lvert P(\lambda)\rvert \le 6\times10^{-14}`$ e soma e produto das raízes de acordo com Vieta. O resultado também reproduz exatamente o do código original do PPC2 (as quatro raízes e as sete raízes da validação).

**Item 5: o que os autovalores dizem sobre o sistema?**
- **Estabilidade:** as quatro raízes têm parte real negativa, então o sistema é **assintoticamente estável**: qualquer perturbação decai a zero.
- **Modos oscilatórios:** as partes imaginárias são não nulas, e portanto os dois modos são **subamortecidos** ($`\zeta < 1`$): o sistema oscila enquanto decai. Não há modo superamortecido.
- **Modo 1 (lento):** $`\omega_n = 1{,}87`$ rad/s (período amortecido $`3{,}4`$ s), $`\zeta = 0{,}19`$ e constante de tempo $`\tau = 2{,}87`$ s. As duas massas se movem **em fase**, e a massa 2, que é a livre, oscila com uma amplitude 3,3 vezes maior que a da massa 1.
- **Modo 2 (rápido):** $`\omega_n = 4{,}64`$ rad/s (período $`1{,}5`$ s), $`\zeta = 0{,}46`$ e $`\tau = 0{,}46`$ s. As massas se movem **em oposição de fase**, e a massa 1 oscila com uma amplitude 3,3 vezes maior que a da massa 2. Esse modo decai cerca de 6 vezes mais rápido que o modo 1.
- Por decair mais devagar, o **modo 1 domina a resposta livre** depois de um tempo curto.
- Uma observação adicional: com os dados da APC2, $`C = 0{,}2\,K`$ (amortecimento proporcional à rigidez). Por isso as formas modais são reais (fases de $`0°`$ e $`-180°`$, como na tabela), e $`\zeta = 0{,}1\,\omega_n`$ nos dois modos (0,187 e 0,464). As duas formas modais $`(1;\, 3{,}30)`$ e $`(1;\, -0{,}303)`$ também são ortogonais em relação a $`M`$ (produto $`1 - 3{,}30\cdot 0{,}303 \approx 0`$).

**Item 6: como foi feita a varredura de $`(r_0, s_0)`$?**
O módulo `fractal_bairstow.py` percorre uma malha $`200 \times 200`$ e, em cada ponto, executa a busca do primeiro fator, guardando o número de iterações e o par $`(r, s)`$ encontrado (ou a falha). A mesma função `encontrar_fator_quadratico` do cálculo das raízes é usada, então a varredura mede exatamente o método validado.

**Item 7: que padrões aparecem no fractal?**
- **APC2:** em $`[-3, 3]^2`$ todos os pontos convergem, e o mapa de iterações tem faixas suaves de 4 a 8 iterações (crescem com $`r_0`$ positivo). Sem pontos pretos, **não há fractal "clássico"** com fronteiras caóticas nessa janela: a razão é que, nesse intervalo, só o fator do modo 1 atrai as aproximações iniciais. O fator do modo 2 fica fora da janela ($`s = -21{,}5`$).
- **Janela maior:** as duas bacias aparecem, e a fronteira entre elas tem estrutura irregular (ilhas e filamentos do modo 2 dentro da região do modo 1), que é o início do comportamento fractal.
- **7ª ordem:** o mapa é **quase simétrico em $`r_0 \to -r_0`$** (o polinômio é ímpar, então seus fatores se espelham; 99,9% dos pontos têm o mesmo número de iterações nos pontos espelhados) e mostra filamentos e regiões pretas bem estruturados, com número de iterações muito alto perto das fronteiras entre bacias. Essa é a assinatura de um fractal de Newton, no qual regiões de baixa e alta iteração se intercalam em todas as escalas.

## 11. Validação metodológica

**a) Polinômio da APC2.** Expandir $`\det(\lambda^2 M + \lambda C + K)`$ a partir de $`M`$, $`C`$ e $`K`$ dá exatamente $`[1, 5, 28, 30, 75]`$ (diferença máxima $`0`$).

**b) Raízes conhecidas.** Em graus de 1 a 7, o erro máximo nas raízes é de até $`2{,}2\times10^{-16}`$. O polinômio de 7ª ordem foi construído por multiplicação de monômios.

**c) Resíduo e relações de Vieta.** As raízes da APC2 têm $`\lvert P(\lambda)\rvert \le 6{,}4\times10^{-14}`$; a soma ($`-5`$) e o produto ($`75`$) batem com $`-a_3/a_4`$ e $`a_0/a_4`$.

**d) Convergência quadrática.** O número de dígitos corretos dobra aproximadamente a cada iteração (seção 9), o que é uma assinatura do método de Newton: um erro na derivada (as sequências $`c`$) quebraria esse comportamento.

**e) Coerência física.** Os fatores $`(r, s)`$ encontrados coincidem com $`(2\alpha, -\lvert\lambda\rvert^2)`$ dos autovalores, e os modos têm formas reais e ortogonais, como previsto para amortecimento proporcional.

**f) Reprodução do código original.** O código foi refatorado (duas funções com lógica duplicada viraram uma só, o erro relativo foi trocado por um critério misto e o laço que podia não terminar com determinante nulo foi eliminado). As raízes dos dois problemas, 4 raízes da APC2 e 7 do polinômio de 7ª ordem, são as mesmas da versão original, na mesma ordem de saída.

**g) Limitações.** O método exige coeficientes reais e pode falhar com aproximações iniciais ruins (sistema singular ou divergência). Raízes múltiplas deixam o Newton mais lento, e o método não foi testado aqui com elas. Esses casos devem ser tratados como falhas reportadas, nunca silenciadas.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Raízes de polinômios e método de Bairstow.)
- GONTIJO, Rafael Gabler. *Notas de aula do curso de Cálculo Numérico Aplicado*. Brasília: Universidade de Brasília, 2026. (Seção sobre o método de Bairstow e os fractais de Bairstow.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade e Programa para Casa #2*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
