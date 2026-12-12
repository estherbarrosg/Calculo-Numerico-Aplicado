# PPC Surpresa - Método de Gauss-Seidel: Condução de Calor em uma Placa

> PPC surpresa de Cálculo Numérico Aplicado (ENM0227, UnB, 2026/2), prof. Rafael Gabler Gontijo. O enunciado é a atividade prática de programação sobre o método de Gauss-Seidel, entregue e avaliada como PPC (no Aprender3, "Entrega - PPC surpresa"). Este PPC não teve Atividade para Casa (APC).

## 1. Resumo operacional

Uma placa quadrada de lado $`L = 1`$ m conduz calor em regime permanente, sem geração interna. A borda inferior é mantida a 100 °C e as outras três bordas a 20 °C. O programa calcula a temperatura nos nós internos de uma malha uniforme pelo método iterativo de **Gauss-Seidel**, **sem montar a matriz de coeficientes**: cada nó interno recebe a média dos quatro vizinhos.

![Esquema da placa quadrada com as temperaturas de borda e a malha de nós](docs/esquema_placa.png)

*Figura 1: placa quadrada com a base a 100 °C e as outras três bordas a 20 °C. Os pontos pretos são os nós internos (as incógnitas) da malha com $`n = 5`$; em verde, a molécula de cinco pontos usada pelo Gauss-Seidel.*

O programa resolve a placa para $`n = 5`$, $`10`$ e $`20`$ nós internos por direção, informa iterações, erro final, resíduo máximo e a temperatura do nó central ($`n = 5`$), valida o resultado com a **solução analítica** (série de Fourier) e testa uma versão genérica de Gauss-Seidel com **fator de relaxamento** em um sistema 3x3.

Resultado principal: para $`n = 5`$, o método converge em **56 iterações** e a temperatura do nó central é **40,0000 °C**, igual ao valor analítico.

## 2. Fundamentação matemática

A temperatura obedece à equação de Laplace

```math
\frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} = 0
```

Com malha uniforme ($`\Delta x = \Delta y = h = L/(n+1)`$) e diferenças finitas centrais, cada nó interno vale a média dos quatro vizinhos:

```math
T_{i,j} = \frac{T_{i-1,j} + T_{i+1,j} + T_{i,j-1} + T_{i,j+1}}{4}
```

O conjunto dessas $`n^2`$ equações é um sistema linear, resolvido iterativamente. Em Gauss-Seidel, cada nó é atualizado com a própria equação e os valores recém-atualizados são **usados imediatamente** nas contas seguintes da mesma varredura (neste código, os vizinhos da esquerda e de baixo já estão atualizados quando o nó é calculado).

**Critério de parada** (o do enunciado): maior variação de temperatura entre duas varreduras, $`\max\lvert T^{(k+1)} - T^{(k)} \rvert < 10^{-6}`$ °C, com no máximo $`10^5`$ iterações. Esse critério não é o resíduo do sistema linear, por isso o programa também calcula o **resíduo** nos nós internos,

```math
r_{i,j} = 4T_{i,j} - (T_{i-1,j} + T_{i+1,j} + T_{i,j-1} + T_{i,j+1})
```

**Solução analítica de referência.** Subtraindo 20 °C de todas as temperaturas, resta uma borda inferior a 80 °C e as demais a 0 °C, cuja solução por série de Fourier é

```math
T(x, y) = 20 + \sum_{m\ \text{ímpar}} \frac{320}{m\pi}\,\sin(m\pi x)\,\frac{\sinh\big(m\pi(1-y)\big)}{\sinh(m\pi)}
```

No centro da placa, a simetria dá $`T = (100 + 20 + 20 + 20)/4 = 40`$ °C.

**Gauss-Seidel genérico com relaxamento** (para $`A x = b`$): isola-se $`x_i`$ na equação $`i`$,

```math
x_i^{\text{calc}} = \frac{b_i - \sum_{j \ne i} A_{ij}\,x_j}{A_{ii}}, \qquad x_i \leftarrow \lambda\,x_i^{\text{calc}} + (1 - \lambda)\,x_i^{\text{anterior}}
```

$`\lambda = 1`$ é o método padrão, $`\lambda > 1`$ é sobre-relaxamento e $`\lambda < 1`$ é sub-relaxamento. O método converge, por exemplo, se $`A`$ for diagonalmente dominante.

![Mapas de temperatura da placa para n = 5, 10 e 20](outputs/mapas_temperatura.png)

## 3. Algoritmo implementado

**`gauss_seidel_malha_2d`** (versão da placa, sem matriz):

1. Copia a malha inicial, de dimensão $`(n+2) \times (n+2)`$, com as bordas incluídas (a original fica intacta).
2. Enquanto `erro > tolerancia` e `iteracoes < max_iteracoes`: percorre só os nós internos, `j` e `i` de 1 a $`n`$. Para cada um, guarda o valor antigo, atualiza com a média dos quatro vizinhos e acumula a maior diferença em `erro`.
3. Devolve a malha, o número de iterações, o erro final e se houve convergência. As bordas **nunca são atualizadas**: são condições de contorno.

**Convenção de índices.** As temperaturas ficam em `temperaturas[j][i]`: `j` é a linha (direção $`y`$, `j = 0` é a borda inferior) e `i` é a coluna (direção $`x`$). O nó central de $`n = 5`$ é `[3][3]` em Python, que corresponde ao $`T(4,4)`$ do enunciado (índices a partir de 1).

**`gauss_seidel_sistema`** (versão genérica): varre as $`n`$ incógnitas, aplica a fórmula com relaxamento, registra o histórico e para quando o maior erro **relativo** entre varreduras fica abaixo da tolerância. Devolve `None` se encontrar um elemento nulo na diagonal.

## 4. Organização da pasta

```
PPC_Surpresa_Gauss_Seidel_Placa/
├── README.md              Este arquivo
├── main.py                Script principal: resolve, valida, testa o caso genérico; respostas das questões rápidas
├── problema_placa.py      Dados da placa, malha com contorno e solução analítica; sem método numérico
├── gauss_seidel.py        Gauss-Seidel da malha 2D e do sistema linear genérico (com relaxamento)
├── graficos.py            Gera as figuras de outputs/ (usa matplotlib)
├── docs/
│   └── esquema_placa.png  Esquema do problema (Figura 1 deste README)
└── outputs/
    ├── resultados.txt         Relatório gerado pelo main.py
    ├── temperaturas_n5.txt    Matriz de temperaturas (com as bordas), n = 5
    ├── temperaturas_n10.txt   Matriz de temperaturas (com as bordas), n = 10
    ├── temperaturas_n20.txt   Matriz de temperaturas (com as bordas), n = 20
    ├── mapas_temperatura.png  Figura: mapas de temperatura
    └── erro_vs_malha.png      Figura: erro na região central x espaçamento da malha
```

## 5. Dicionário de variáveis

### `problema_placa.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `lado_placa` | $`L`$, lado da placa quadrada | m | float |
| `temperatura_inicial` | chute inicial de todos os nós | °C | float |
| `temperatura_borda_inferior` | temperatura da borda inferior (100) | °C | float |
| `temperatura_demais_bordas` | temperatura das outras bordas (20) | °C | float |
| `n` | número de nós internos por direção | - | int |
| `temperaturas` | malha $`(n+2) \times (n+2)`$, indexada por `[j][i]` | °C | lista de listas |
| `x`, `y` | posição em que se avalia a solução analítica | m | float |
| `numero_termos` | limite do índice $`m`$ da série (usa só os ímpares) | - | int |
| `soma` | soma parcial da série | °C | float |
| `m`, `a` | índice da série e $`a = m\pi`$ | - | int, float |
| `razao_senos_hiperbolicos` | $`\sinh(a(1-y))/\sinh(a)`$, calculada com exponenciais para evitar números enormes | - | float |

### `gauss_seidel.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `temperaturas_iniciais` | malha com bordas e chute inicial (não é modificada) | °C | lista de listas |
| `tolerancia` | tolerância do critério de parada | °C (malha) ou fração (sistema) | float |
| `max_iteracoes` | número máximo de varreduras | - | int |
| `temperaturas` | cópia de trabalho da malha | °C | lista de listas |
| `tamanho` | dimensão da malha, $`n + 2`$ | - | int |
| `iteracoes` | contador de varreduras | - | int |
| `erro`, `erro_final` | maior variação de um nó numa varredura | °C | float |
| `convergiu` | indica se o critério de parada foi atendido | - | bool |
| `valor_antigo` | temperatura do nó antes da atualização | °C | float |
| `maior_residuo`, `residuo` | maior resíduo e resíduo de um nó | - | float |
| `matriz_A`, `vetor_b` | sistema $`A x = b`$ do caso genérico | - | lista de listas, lista |
| `relaxamento` | fator $`\lambda`$ | - | float |
| `solucao`, `solucao_anterior` | vetor $`x`$ atual e o da varredura anterior | - | lista de float |
| `historico` | uma tupla por varredura: (k, x, erro relativo máximo) | - | lista de tuplas |
| `iteracao`, `i`, `j` | contador de varreduras e índices | - | int |
| `soma`, `valor_calculado` | acumulador e $`x_i^{\text{calc}}`$ | - | float |
| `variacao`, `erro_maximo` | variação relativa de $`x_i`$ e o maior valor numa varredura | - | float |
| `produto` | $`\sum_j A_{ij}x_j`$ em `residuo_maximo_sistema` | - | float |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `valores_n` | malhas simuladas: 5, 10 e 20 | - | lista de int |
| `tolerancia`, `max_iteracoes` | critério de parada da placa: $`10^{-6}`$ °C e $`10^5`$ iterações | °C, - | float, int |
| `numero_termos_serie` | termos da série analítica (400) | - | int |
| `limite_regiao_central` | a região central vai de 0,25 a 0,75 m em $`x`$ e $`y`$ | m | float |
| `matriz_exemplo`, `vetor_exemplo` | sistema 3x3 diagonalmente dominante do teste genérico | - | lista de listas, lista |
| `tolerancia_exemplo`, `max_iteracoes_exemplo` | critério de parada do teste genérico (erro relativo $`10^{-6}`$; 100 iterações) | - | float, int |
| `fatores_relaxamento` | valores de $`\lambda`$ testados: 0,8; 1,0; 1,1; 1,2 | - | lista de float |
| `solucoes` | dicionário com a malha resolvida de cada $`n`$ | °C | dicionário |
| `centro`, `centro_analitico` | temperatura do nó central, numérica e analítica | °C | float |
| `espacamento` | $`h = L/(n+1)`$ | m | float |
| `erro_central`, `erro_total` | maior erro contra a solução analítica na região central e em todos os nós | °C | float |
| `relatorio`, `texto_relatorio` | linhas e texto do relatório | - | lista de str, str |
| `pasta_do_script`, `pasta_de_saida` | caminhos para salvar em `outputs/` | - | str |

### `graficos.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `meio_espacamento` | $`h/2`$, usado para centrar cada célula na posição do nó | m | float |
| `limites` | `extent` do `imshow`: de $`-h/2`$ a $`L + h/2`$ | m | lista de float |
| `espacamentos`, `erros_centrais` | $`h`$ e erro da região central de cada malha | m, °C | lista de float |
| `referencia` | reta de segunda ordem ($`\propto h^2`$) para comparação | °C | lista de float |
| `figura`, `eixos`, `eixo`, `imagem`, `barra` | objetos do matplotlib | - | objetos |

## 6. Dependências e bibliotecas

- `main.py`, `problema_placa.py` e `gauss_seidel.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). Nenhum pacote precisa ser instalado, e **nenhum resolvedor pronto** é usado.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados da placa ficam no início de `problema_placa.py`; as malhas, a tolerância e o teste genérico ficam no início de `main.py`.

**Saídas:**
- Console e `outputs/resultados.txt`: tabela de iterações, erro final e resíduo por malha; matriz de temperaturas para $`n = 5`$; temperatura do nó central; validação contra a solução analítica; teste do Gauss-Seidel genérico.
- `outputs/temperaturas_n5.txt`, `temperaturas_n10.txt` e `temperaturas_n20.txt`: matrizes de temperatura incluindo as bordas (item (a) do enunciado), com a borda superior na primeira linha e a inferior na última, como na figura do enunciado.
- `outputs/mapas_temperatura.png` e `outputs/erro_vs_malha.png`: figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `PPC_Surpresa_Gauss_Seidel_Placa`:

```bash
python main.py       # resolve a placa e gera os arquivos de outputs/
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python PPC_Surpresa_Gauss_Seidel_Placa/main.py`); as saídas são sempre salvas na pasta `outputs/` deste PPC. O `main.py` leva alguns segundos por causa da malha com $`n = 20`$ e da série analítica de 400 termos.

## 9. Resultados

| $`n`$ | $`h`$ (m) | Iterações | Convergiu | Erro final (°C) | $`\max\lvert r \rvert`$ |
|---|---|---|---|---|---|
| 5 | 0,16667 | 56 | sim | 8,49e-07 | 1,70e-06 |
| 10 | 0,09091 | 178 | sim | 9,70e-07 | 1,86e-06 |
| 20 | 0,04762 | 598 | sim | 9,79e-07 | 1,94e-06 |

Temperatura do nó central ($`n = 5`$, $`T(4,4)`$ do enunciado): **40,0000 °C**. Matriz completa de temperaturas para $`n = 5`$ (°C), com a borda superior na primeira linha:

```
 20.00   20.00   20.00   20.00   20.00   20.00   20.00
 20.00   22.51   24.28   24.91   24.28   22.51   20.00
 20.00   25.74   29.70   31.08   29.70   25.74   20.00
 20.00   30.77   37.69   40.00   37.69   30.77   20.00
 20.00   39.64   50.30   53.54   50.30   39.64   20.00
 20.00   57.49   70.34   73.55   70.34   57.49   20.00
 20.00  100.00  100.00  100.00  100.00  100.00   20.00
```

**Teste do Gauss-Seidel genérico** (sistema 3x3 diagonalmente dominante, erro relativo $`10^{-6}`$):

| $`\lambda`$ | Iterações | $`x_1`$ | $`x_2`$ | $`x_3`$ |
|---|---|---|---|---|
| 0,8 | 12 | 2,469238 | 4,506778 | 2,376434 |
| 1,0 | 7 | 2,469239 | 4,506778 | 2,376434 |
| 1,1 | 10 | 2,469239 | 4,506778 | 2,376434 |
| 1,2 | 13 | 2,469239 | 4,506778 | 2,376434 |

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt).

## 10. Questões para discussão

As respostas às três "questões rápidas" do enunciado também estão como comentários no fim de `main.py`, como o enunciado pede.

**a) Por que as temperaturas das bordas não são atualizadas?**
As bordas são as **condições de contorno**: temperaturas impostas e conhecidas desde o início (100 °C embaixo e 20 °C nas demais), portanto não são incógnitas. A equação "média dos quatro vizinhos" só vale para nós internos, e o objetivo é calcular a temperatura apenas neles. Por isso os laços percorrem somente os índices de 1 a $`n`$.

**b) O que diferencia a atualização de Gauss-Seidel da de Jacobi?**
No Jacobi, todos os nós de uma varredura são calculados somente com valores da varredura **anterior** (é preciso guardar uma segunda matriz). No Gauss-Seidel, cada nó usa **imediatamente** os valores que acabaram de ser atualizados na mesma varredura. Isso dispensa a matriz extra e, em geral, converge em cerca de metade das iterações do Jacobi.

**c) Como o número de iterações muda quando a malha é refinada?**
Aumenta bastante: 56 iterações para $`n = 5`$, 178 para $`n = 10`$ e 598 para $`n = 20`$. Dobrar $`n`$ multiplica as iterações por um fator próximo de 4 (3,2 e 3,4 nesta execução), ou seja, as iterações crescem aproximadamente com $`1/h^2`$. Com nós mais próximos, a informação das bordas leva mais varreduras para se propagar até o centro. Cada varredura também fica mais cara, porque há $`n^2`$ nós para atualizar.

Como conferência teórica (ordem de grandeza): para o problema-modelo de Laplace, o raio espectral do Gauss-Seidel é $`\rho = \cos^2\!\big(\pi/(n+1)\big)`$, e o número de iterações para reduzir o erro por $`10^{-6}`$ é da ordem de $`\ln(10^{-6})/\ln\rho`$. Isso dá 48, 167 e 615 iterações para $`n = 5`$, 10 e 20, contra 56, 178 e 598 observadas, o que confirma o comportamento $`\propto 1/h^2`$. (A diferença se deve ao critério de parada, que usa a variação entre varreduras, e não o erro verdadeiro.)

**d) O resíduo confirma a solução?**
Sim. $`\max\lvert r \rvert`$ é da ordem de $`10^{-6}`$ nas três malhas, compatível com a tolerância pedida. Esse resíduo mede o atendimento das equações discretizadas, e o erro de parada mede só a variação entre varreduras: são conferências diferentes, e as duas ficam abaixo de $`2\times10^{-6}`$ °C.

**e) Sobre o relaxamento no teste genérico.**
Neste sistema 3x3, o Gauss-Seidel padrão ($`\lambda = 1`$) foi o mais rápido (7 iterações). O sub-relaxamento ($`\lambda = 0{,}8`$: 12 iterações) e o sobre-relaxamento ($`\lambda = 1{,}1`$: 10; $`\lambda = 1{,}2`$: 13) foram mais lentos. Não vale generalizar: o valor ótimo de $`\lambda`$ depende do problema (para a malha de Laplace, o sobre-relaxamento costuma ajudar bastante), e neste exemplo, que já converge rápido por ser fortemente diagonal dominante, não ajudou.

## 11. Validação metodológica

**a) Temperatura central analítica.** A série de Fourier dá $`40{,}0000`$ °C no centro, que coincide com a média das quatro bordas por simetria. A diferença para o valor numérico ($`n = 5`$) é $`2{,}55\times10^{-6}`$ °C.

**b) Convergência da discretização na região central.** Comparando com a série analítica nos nós com $`0{,}25 \le x, y \le 0{,}75`$ m:

| $`n`$ | Erro máximo na região central (°C) | Erro máximo em todos os nós (°C) |
|---|---|---|
| 5 | 0,3607 | 0,7543 |
| 10 | 0,1760 | 0,5902 |
| 20 | 0,0479 | 0,5756 |

Na região central, o erro cai de forma consistente com a ordem esperada do esquema (segunda ordem, $`\propto h^2`$): a ordem observada vai de cerca de 1,2 (entre $`n = 5`$ e 10) a cerca de 2,0 (entre $`n = 10`$ e 20). A figura abaixo compara os erros com uma reta de referência $`\propto h^2`$. Como a região central contém conjuntos diferentes de nós em cada malha, os valores intermediários são menos limpos.

![Erro na região central em função do espaçamento da malha](outputs/erro_vs_malha.png)

**c) Por que o erro máximo em todos os nós não diminui?** Fica em torno de 0,58 °C e o maior erro ocorre sempre no mesmo nó de índices $`(i, j) = (2, 1)`$, **perto do canto inferior**. A condição de contorno tem uma descontinuidade nos cantos (100 °C na borda inferior contra 20 °C nas laterais), e a solução contínua é singular nessa região. O problema discreto, que mantém os cantos a 20 °C, difere do contínuo em uma região de tamanho $`h`$ ao redor do canto, e esse desvio não diminui quando a malha é refinada. Esta é a interpretação mais coerente com o que foi medido (o erro cai no interior e fica constante no canto), mas **não foi isolada por um teste separado**.

**d) Resíduo.** $`\max\lvert r \rvert \approx 2\times10^{-6}`$ nas três malhas, ou seja, as equações discretizadas são satisfeitas dentro da tolerância.

**e) Sistema genérico.** Para o sistema 3x3, a solução do Gauss-Seidel ($`2{,}469239;\ 4{,}506778;\ 2{,}376434`$) coincide, nas casas mostradas, com a obtida pela regra de Cramer ($`2{,}4692388;\ 4{,}5067779;\ 2{,}3764338`$).

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulos sobre métodos iterativos para sistemas lineares: Gauss-Seidel e relaxamento; e sobre equações diferenciais parciais elípticas: equação de Laplace.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Condução bidimensional em regime permanente e método das diferenças finitas.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Método de Gauss-Seidel: Condução de Calor em uma Placa*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
