# Atividade Prática 05 - Eliminação Gaussiana (Ingênua e com Pivoteamento Parcial)

> Atividade prática proposta em aula para treinar a eliminação gaussiana. Não é um PPC.
> Esta pasta reúne **duas atividades do professor** que usam o mesmo método e, por isso, o mesmo código:
> **05a** (eliminação ingênua, rede de reatores) e **05b** (pivoteamento parcial e condicionamento, estrutura de barras).

## 1. Resumo operacional

Os dois problemas são sistemas lineares densos $`A\,x = b`$ resolvidos **sem nenhuma função pronta** de álgebra linear:

| Atividade | Problema físico | O que se treina | Script |
|---|---|---|---|
| **05a** | Rede de cinco reatores de mistura em regime permanente: concentrações $`c_1, \dots, c_5`$ | Eliminação gaussiana **ingênua**, substituição retroativa, resíduo, contagem de FLOPs, falha com pivô nulo | `main_reatores.py` |
| **05b** | Nó com duas barras (sistema 2x2) e treliça de cinco barras (sistema 5x5): esforços axiais $`F_1, \dots, F_5`$ | **Pivoteamento parcial**, diferença entre *condicionamento* (do problema) e *estabilidade* (do algoritmo), precisão reduzida | `main_barras.py` |

Resultados principais:

- **05a:** $`c = (11{,}5094;\ 11{,}5094;\ 19{,}0566;\ 16{,}9983;\ 11{,}5094)`$ mg/m³, resíduo máximo $`7{,}1\times10^{-15}`$, 115 FLOPs (iguais à previsão teórica).
- **05b:** os dois métodos recuperam $`F_{ref}`$ com erro de ~$`10^{-11}`$ N em precisão dupla, mas o problema da configuração C (barras quase paralelas) é **mal condicionado**, e o pivoteamento **não** elimina essa sensibilidade.

## 2. Fundamentação matemática

### 2.1 Eliminação gaussiana

A eliminação transforma $`A x = b`$ em um sistema triangular superior equivalente. Para cada coluna-pivô $`k = 1, \dots, n-1`$ e cada linha abaixo $`i = k+1, \dots, n`$:

```math
m_{ik} = \frac{A_{ik}}{A_{kk}}, \qquad L_i \leftarrow L_i - m_{ik}\,L_k \quad (\text{em } A \text{ e em } b)
```

Em seguida, a **substituição retroativa** calcula as incógnitas de baixo para cima:

```math
x_n = \frac{b_n}{A_{nn}}, \qquad x_i = \frac{b_i - \sum_{j=i+1}^{n} A_{ij}\,x_j}{A_{ii}}
```

Na versão **ingênua**, o pivô é sempre $`A_{kk}`$. Se ele for nulo, o multiplicador não existe. No **pivoteamento parcial**, antes de eliminar a coluna $`k`$ procura-se, entre as linhas $`k, \dots, n`$, a linha $`p`$ que maximiza $`\lvert A_{pk} \rvert`$ e troca-se $`L_k \leftrightarrow L_p`$ (em $`A`$ e em $`b`$). Trocar linhas apenas reordena as equações, então **o sistema e a solução não mudam**.

### 2.2 Custo computacional (05a)

Seja $`p = n-1-k`$ o número de linhas abaixo do pivô, com $`p`$ de 1 a $`n-1`$. Para cada linha há 1 divisão, $`p`$ multiplicações e $`p`$ subtrações no laço de $`j`$, mais 1 multiplicação e 1 subtração em $`b`$. A substituição retroativa faz $`n`$ divisões, $`n(n-1)/2`$ multiplicações e $`n(n-1)/2`$ subtrações. Somando:

```math
\text{mult/div} = \frac{n^3 + 3n^2 - n}{3}, \qquad \text{soma/sub} = \frac{2n^3 + 3n^2 - 5n}{6}, \qquad \text{total} = \frac{4n^3 + 9n^2 - 7n}{6} \approx \frac{2}{3}n^3
```

Para $`n = 5`$: 65 + 50 = **115 FLOPs**. O programa conta as operações dentro dos próprios laços (sem valores pré-calculados) e compara com essa fórmula.

### 2.3 Condicionamento e estabilidade (05b)

- **Condicionamento** é propriedade do **problema**: mede quanto a solução varia quando os dados variam, qualquer que seja o algoritmo. Usa-se o número de condição $`\text{cond}(A) = \lVert A \rVert \, \lVert A^{-1} \rVert`$ (aqui na norma infinito). Vale $`\dfrac{\lVert \Delta x \rVert}{\lVert x \rVert} \le \text{cond}(A)\,\dfrac{\lVert \Delta b \rVert}{\lVert b \rVert}`$, um **limite superior** (a amplificação real depende da direção da perturbação).
- **Estabilidade** é propriedade do **algoritmo**: indica se ele acrescenta erro além do que o condicionamento já impõe.

Para o nó de duas barras, com $`\theta_1, \theta_2`$ medidos a partir da vertical,

```math
\underbrace{\begin{pmatrix} \sin\theta_1 & \sin\theta_2 \\ \cos\theta_1 & \cos\theta_2 \end{pmatrix}}_{A_2} \begin{pmatrix} F_1 \\ F_2 \end{pmatrix} = -\begin{pmatrix} P_x \\ P_y \end{pmatrix}, \qquad \det A_2 = \sin\theta_1\cos\theta_2 - \sin\theta_2\cos\theta_1 = \sin(\theta_1 - \theta_2)
```

Quando as barras ficam paralelas, $`\theta_1 - \theta_2 \to 0`$, o determinante tende a zero e a matriz tende a ser singular.

O sistema 5x5 (três nós, cinco barras, $`\varphi = 45^\circ`$) é

```math
A = \begin{pmatrix} \sin\theta_1 & \sin\theta_2 & 1 & 0 & 0 \\ \cos\theta_1 & \cos\theta_2 & 0 & 0 & 0 \\ 0 & 0 & -1 & \cos\varphi & 0 \\ 0 & 0 & 0 & -\sin\varphi & -1 \\ 0 & 0 & 0 & 0 & 1 \end{pmatrix}, \qquad b = A\,F_{ref}, \quad F_{ref} = (100, -80, 20, 35, 15)^T \text{ N}
```

O vetor $`F_{ref}`$ **não é entregue ao algoritmo**: serve só para gerar $`b`$ consistente e para medir o erro depois.

![Número de condição x amplificação real de uma perturbação, configurações A, B e C](outputs/sensibilidade_2x2.png)

## 3. Algoritmo implementado

Existe **uma única** função `eliminacao_gaussiana` em `sistemas_lineares.py`, com um parâmetro `usar_pivoteamento`. A versão ingênua e a versão com pivoteamento são dois nomes curtos que a chamam (`eliminacao_ingenua` e `eliminacao_pivoteamento_parcial`). Assim o procedimento não é duplicado (princípio DRY).

1. Copia $`A`$ e $`b`$ (as entradas originais ficam intactas, o que é necessário para o resíduo).
2. Define o limite de pivô nulo, **relativo à escala da matriz**: $`\lvert \text{pivô} \rvert \le \text{tol} \cdot \max\lvert A_{ij} \rvert`$, com $`\text{tol} = 10^{-12}`$. Um limite absoluto fixo não serve para todas as unidades.
3. Para cada coluna $`k`$: escolhe a linha pivô (só se `usar_pivoteamento`), interrompe se o pivô for nulo, troca as linhas, zera a coluna abaixo do pivô e **guarda o estado** para impressão.
4. Verifica o último pivô e faz a substituição retroativa.
5. Conta multiplicações/divisões e somas/subtrações em dois contadores independentes. Comparações, trocas de linhas e índices **não** entram na conta.

**Precisão reduzida.** O parâmetro `algarismos_significativos` arredonda o resultado de **cada operação** para $`n`$ algarismos significativos (função `arredondar`). Isso simula uma máquina de precisão curta, o que é diferente de apenas imprimir menos casas decimais.

## 4. Organização da pasta

```
05_Eliminacao_Gaussiana/
├── README.md                     Este arquivo
├── main_reatores.py              05a: resolve a rede de reatores (eliminação ingênua)
├── main_barras.py                05b: condicionamento, pivoteamento e precisão reduzida
├── problema_reatores.py          Dados e equações dos reatores; sem método numérico
├── problema_barras.py            Dados e matrizes das barras (2x2 e 5x5); sem método numérico
├── sistemas_lineares.py          Eliminação gaussiana, normas, resíduo, número de condição (genérico)
├── relatorio.py                  Imprime o relatório no console e salva em outputs/
├── graficos.py                   Gera a figura de outputs/ (usa matplotlib)
└── outputs/
    ├── resultados_reatores.txt   Relatório do 05a
    ├── resultados_barras.txt     Relatório do 05b
    └── sensibilidade_2x2.png     Figura: condição x amplificação real
```

## 5. Dicionário de variáveis

### `problema_reatores.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `vazao_01`, `vazao_03` | $`Q_{01}`$, $`Q_{03}`$: alimentações externas dos reatores 1 e 3 | m³/min | float |
| `concentracao_01`, `concentracao_03` | $`c_{01}`$, $`c_{03}`$: concentrações dessas alimentações | mg/m³ | float |
| `vazao_12`, `vazao_15` | $`Q_{12}`$, $`Q_{15}`$: reator 1 para os reatores 2 e 5 | m³/min | float |
| `vazao_23`, `vazao_24`, `vazao_25` | $`Q_{23}`$, $`Q_{24}`$, $`Q_{25}`$: reator 2 para os reatores 3, 4 e 5 | m³/min | float |
| `vazao_31`, `vazao_34` | $`Q_{31}`$, $`Q_{34}`$: reator 3 para os reatores 1 e 4 | m³/min | float |
| `vazao_44`, `vazao_54`, `vazao_55` | $`Q_{44}`$ (saída do reator 4), $`Q_{54}`$ (reator 5 para 4), $`Q_{55}`$ (saída do reator 5) | m³/min | float |
| `matriz_A`, `vetor_b` | $`A`$ (5x5) e $`b`$ do sistema $`A c = b`$ | - e mg/min | lista de listas, lista |
| `concentracoes` | $`[c_1, \dots, c_5]`$ (argumento de `balanco_global_massa`) | mg/m³ | lista de float |
| `massa_entrando`, `massa_saindo` | massa que entra e que sai da planta | mg/min | float |

### `problema_barras.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `configuracoes_angulares` | lista (nome, $`\theta_1`$, $`\theta_2`$) das configurações A, B e C | graus | lista de tuplas |
| `angulo_phi` | $`\varphi`$: ângulo da barra 4 abaixo da horizontal | graus | float |
| `forcas_referencia_2x2`, `forcas_referencia_5x5` | $`F_{ref}`$ dos dois sistemas | N | lista de float |
| `theta1_graus`, `theta2_graus`, `phi_graus` | ângulos recebidos pelas funções | graus | float |
| `seno1`, `seno2`, `cosseno1`, `cosseno2`, `seno_phi`, `cosseno_phi` | senos e cossenos já em radianos internamente | - | float |

### `sistemas_lineares.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `matriz_A`, `vetor_b` | sistema de entrada (não é modificado) | - | lista de listas, lista |
| `usar_pivoteamento` | `True` liga o pivoteamento parcial | - | bool |
| `tolerancia_pivo` | tolerância relativa para pivô nulo | - | float |
| `algarismos_significativos` | algarismos da precisão reduzida (`None` = precisão da máquina) | - | int ou None |
| `n` | dimensão do sistema | - | int |
| `A`, `b` | cópias de trabalho, modificadas durante a eliminação | - | lista de listas, lista |
| `limite_pivo` | $`\text{tol} \cdot \max\lvert A_{ij} \rvert`$, abaixo do qual o pivô é nulo | - | float |
| `etapas` | uma tupla por coluna: ($`k`$, $`p`$, pivô, matriz, vetor $`b`$), com $`k`$ e $`p`$ contados a partir de 1 | - | lista de tuplas |
| `contagem_mult_div`, `contagem_soma_sub` | contadores de FLOPs | - | int |
| `k`, `i`, `j` | índices de coluna-pivô, linha eliminada e coluna atualizada | - | int |
| `linha_pivo` | linha escolhida como pivô | - | int |
| `multiplicador` | $`m_{ik}`$ | - | float |
| `produto`, `produto_b` | $`m_{ik} A_{kj}`$ e $`m_{ik} b_k`$ | - | float |
| `solucao` | vetor $`x`$ (`None` se pivô nulo) | - | lista de float |
| `soma` | acumulador da substituição retroativa | - | float |
| `casas_decimais` | casas usadas por `arredondar` | - | int |
| `determinante`, `inversa` | usados em `numero_condicao_infinito_2x2` | - | float, lista de listas |
| `matriz`, `vetor`, `linha`, `valor`, `maior`, `resultado` | argumentos e acumuladores das funções auxiliares (`maior_valor_absoluto`, `produto_matriz_vetor`, `residuo`, normas, `formatar_sistema`) | - | lista, float |

### `main_reatores.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `tolerancia_pivo` | tolerância relativa de pivô nulo, $`10^{-12}`$ | - | float |
| `concentracoes_enunciado` | valores esperados, só para conferência | mg/m³ | lista de float |
| `matriz_pivo_nulo`, `vetor_pivo_nulo` | sistema 2x2 com pivô inicial nulo, para a questão (j) | - | lista de listas, lista |
| `concentracoes` | solução calculada | mg/m³ | lista de float |
| `vetor_residuo` | $`r = A_{orig} c - b_{orig}`$ | mg/min | lista de float |
| `teorico_mult_div`, `teorico_soma_sub` | contagem teórica de FLOPs | - | int |
| `maior_diferenca` | maior diferença em relação ao enunciado | mg/m³ | float |
| `soma_p`, `soma_p2` | $`\sum p`$ e $`\sum p^2`$, em `flops_teoricos` | - | int |
| `relatorio` | linhas de texto do relatório | - | lista de str |

### `main_barras.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `tolerancia_pivo` | tolerância relativa de pivô nulo, $`10^{-12}`$ | - | float |
| `perturbacao` | perturbação somada a uma componente de $`b`$ | N | float |
| `precisoes_reduzidas` | algarismos significativos simulados (4 e 6) | - | lista de int |
| `indice_perturbado_pedido` | componente de $`b`$ pedida pelo enunciado ($`b_2`$, vertical) | - | int |
| `indice_perturbado_extra` | componente extra ($`b_1`$, horizontal), para comparação | - | int |
| `cenarios_5x5` | configurações A e C usadas no sistema 5x5 | - | lista de tuplas |
| `solucao`, `etapas`, `mult_div`, `soma_sub` | saídas da eliminação | - | ver `sistemas_lineares.py` |
| `erro` | $`\lVert F_{calc} - F_{ref} \rVert_\infty`$ | N | float |
| `norma_residuo` | $`\lVert r \rVert_\infty`$ | N | float |
| `variacao_y`, `variacao_x` | $`\lVert \Delta F \rVert`$ para perturbação vertical e horizontal | N | float |
| `seno_diferenca` | $`\sin(\theta_1 - \theta_2)`$, para comparar com o determinante | - | float |

### `graficos.py` e `relatorio.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `condicoes` | números de condição das configurações A, B e C | - | lista de float |
| `amplificacoes_verticais`, `amplificacoes_horizontais` | $`\lVert \Delta F \rVert / \lVert \Delta b \rVert`$ medidos | - | lista de float |
| `linhas`, `nome_arquivo` | texto do relatório e nome do arquivo salvo em `outputs/` | - | lista de str, str |

## 6. Dependências e bibliotecas

- `main_reatores.py`, `main_barras.py`, `problema_*.py`, `sistemas_lineares.py` e `relatorio.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). Nenhum pacote precisa ser instalado, e **nenhum resolvedor pronto de sistemas lineares** é usado.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para o gráfico.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados físicos ficam no início de `problema_reatores.py` e `problema_barras.py`; a configuração dos experimentos (tolerância, perturbação, algarismos significativos) fica no início de `main_reatores.py` e `main_barras.py`.

**Saídas:**
- Console e `outputs/resultados_reatores.txt`: sistema original, matriz após cada pivô, concentrações, resíduo, validação, FLOPs e a falha com pivô nulo.
- Console e `outputs/resultados_barras.txt`: tabela do sistema 2x2, cenários A e C do sistema 5x5 (forças, erro, resíduo, trocas de linhas, etapas do pivoteamento), precisão reduzida, sensibilidade e o caso $`\theta_1 = \theta_2`$.
- `outputs/sensibilidade_2x2.png`: figura gerada por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `05_Eliminacao_Gaussiana`:

```bash
python main_reatores.py   # atividade 05a
python main_barras.py     # atividade 05b
python graficos.py        # figura do 05b
```

Também funciona a partir da raiz do repositório (por exemplo, `python Atividades_Praticas/05_Eliminacao_Gaussiana/main_reatores.py`); as saídas são sempre salvas na pasta `outputs/` desta atividade.

## 9. Resultados

### 9.1 Reatores (05a)

| Concentração | $`c_1`$ | $`c_2`$ | $`c_3`$ | $`c_4`$ | $`c_5`$ |
|---|---|---|---|---|---|
| Calculada (mg/m³) | 11,5094 | 11,5094 | 19,0566 | 16,9983 | 11,5094 |
| Enunciado (mg/m³) | 11,5094 | 11,5094 | 19,0566 | 16,9983 | 11,5094 |

Maior diferença para o enunciado: $`3{,}4\times10^{-5}`$ (o enunciado tem 4 casas decimais). Resíduo máximo $`\lVert r \rVert_\infty = 7{,}11\times10^{-15}`$. Relatório completo, com a matriz após cada pivô, em [`outputs/resultados_reatores.txt`](outputs/resultados_reatores.txt).

| FLOPs ($`n = 5`$) | Contado | Teórico |
|---|---|---|
| Multiplicações e divisões | 65 | 65 |
| Somas e subtrações | 50 | 50 |
| **Total** | **115** | **115** |

### 9.2 Barras (05b)

**Parte 1: nó com duas barras** (perturbação de +0,01 N, $`F_{ref} = (100, -80)`$ N):

| Configuração | $`\lvert\det\rvert = \lvert\sin(\theta_1-\theta_2)\rvert`$ | $`\text{cond}_\infty`$ | $`\lVert\Delta F\rVert`$ (perturbando $`p_y`$) | $`\lVert\Delta F\rVert`$ (perturbando $`p_x`$, extra) |
|---|---|---|---|---|
| A: afastadas (15°, 65°) | 0,766 | 2,4 | 0,0118 N | 0,0126 N |
| B: próximas (10°, 10,1°) | 1,745e-3 | 1,3e3 | 1,005 N | 5,64 N |
| C: quase paralelas (0,01°, 0,02°) | 1,745e-4 | 1,1e4 | 0,0200 N | 57,3 N |

**Parte 2: sistema 5x5** (relatório completo em [`outputs/resultados_barras.txt`](outputs/resultados_barras.txt)):

| Cenário | Método | Erro vs. $`F_{ref}`$ (N) | $`\lVert r \rVert_\infty`$ | Trocas de linhas |
|---|---|---|---|---|
| A | ingênua | 4,3e-14 | 2,8e-14 | nenhuma |
| A | pivoteamento | 7,1e-15 | 7,1e-15 | coluna 1: linha 1 ↔ linha 2 |
| C | ingênua | 6,3e-11 | 4,6e-12 | nenhuma |
| C | pivoteamento | 5,2e-11 | 0 | coluna 1: linha 1 ↔ linha 2 |

**Precisão reduzida** (arredondamento a $`n`$ algarismos significativos em cada operação), erro máximo em N:

| Cenário | Algarismos | Ingênua | Pivoteamento |
|---|---|---|---|
| A | 4 | 1,0e-2 | 1,0e-2 |
| A | 6 | 8,0e-4 | 1,0e-4 |
| C | 4 | 20,0 | 22,7 |
| C | 6 | 0,268 | 0,214 |

**Sensibilidade do 5x5** (pivoteamento, perturbação de +0,01 N): cenário A: $`\lVert\Delta F\rVert = 0{,}0118`$ N (perturbando $`b_2`$) e $`0{,}0126`$ N (perturbando $`b_1`$); cenário C: $`0{,}0200`$ N ($`b_2`$) e **57,3 N** ($`b_1`$).

**FLOPs:** ingênua e pivoteamento fazem 65 + 50 = 115 operações nos dois cenários. Comparações e trocas de linhas não são contadas.

## 10. Questões para discussão

### 05a: Reatores

**a) Qual é o significado físico das cinco incógnitas?**
$`c_i`$ é a concentração da espécie química (em mg/m³) dentro do reator $`i`$, considerada uniforme em todo o volume do reator.

**b) Por que o problema produz um sistema linear?**
Em regime permanente, a massa que entra em cada reator é igual à que sai. Cada termo do balanço é uma vazão **conhecida** vezes uma concentração **desconhecida** ($`Q_{ij}\,c_i`$), ou seja, as incógnitas aparecem só multiplicadas por constantes e somadas. Cinco reatores dão cinco equações lineares acopladas, pois a saída de um reator é a entrada de outro.

**c) Qual é a função do índice $`k`$?**
Ele identifica a coluna do pivô e, ao mesmo tempo, a linha pivô $`L_k`$. Enquanto $`k`$ está fixo, toda a coluna abaixo de $`A_{kk}`$ é zerada.

**d) Qual é a função do índice $`i`$?**
Percorre as linhas abaixo da linha pivô, $`i = k+1, \dots, n`$. Em cada uma, o elemento $`A_{ik}`$ é eliminado.

**e) Qual é a função do índice $`j`$?**
Percorre as colunas da linha $`i`$ que ainda precisam ser atualizadas ($`j = k+1, \dots, n`$) na operação $`A_{ij} \leftarrow A_{ij} - m_{ik} A_{kj}`$. As colunas anteriores a $`k`$ já são zero, então não precisam ser recalculadas.

**f) Por que o algoritmo usa laços aninhados?**
Porque a eliminação tem três níveis de repetição: escolher cada pivô ($`k`$), tratar cada linha abaixo dele ($`i`$) e atualizar cada coluna da linha ($`j`$). É por isso que o custo cresce como $`n^3`$ (cerca de $`\tfrac{2}{3}n^3`$ operações).

**g) O que o multiplicador $`m_{ik}`$ representa?**
É o fator pelo qual a linha pivô é multiplicada antes de ser subtraída da linha $`i`$. Ele é escolhido, $`m_{ik} = A_{ik}/A_{kk}`$, para que o elemento da coluna $`k`$ resulte em exatamente zero.

**h) Por que a substituição retroativa começa pela última equação?**
Depois da eliminação, a última equação tem uma única incógnita ($`A_{nn}\,c_n = b_n`$). A penúltima tem duas, mas uma delas já foi calculada, e assim por diante. A ordem de baixo para cima é a única em que cada passo só usa valores já conhecidos.

**i) O resíduo ficou suficientemente próximo de zero?**
Sim. $`\lVert r \rVert_\infty = 7{,}1\times10^{-15}`$, da ordem do erro de arredondamento da precisão dupla (~$`10^{-16}`$ vezes a escala dos termos). As concentrações também coincidem com o enunciado, e o balanço global fecha: entram 210 mg/min e saem 210 mg/min.

**j) O que aconteceria se um pivô fosse exatamente zero?**
O multiplicador $`m_{ik} = A_{ik}/A_{kk}`$ exigiria uma divisão por zero e o algoritmo ingênuo não prosseguiria. O programa detecta o pivô nulo e interrompe com uma mensagem, como pedido no enunciado. O exemplo do relatório, $`\begin{pmatrix}0&1\\1&0\end{pmatrix}x = (1,1)^T`$, tem solução única, e mesmo assim a versão ingênua falha. Trocar as linhas resolveria, e essa é a ideia do pivoteamento (05b).

### 05b: Barras

**1 (determinante) e a) Qual a relação entre a diferença angular e o determinante?**
$`\det A_2 = \sin(\theta_1 - \theta_2)`$. O determinante vale 0,766 na configuração A, $`1{,}7\times10^{-3}`$ na B e $`1{,}7\times10^{-4}`$ na C. Quando as barras ficam paralelas, $`\theta_1 - \theta_2 \to 0`$, o determinante vai a zero: as duas colunas de $`A_2`$ tornam-se quase iguais e as duas barras deixam de equilibrar cargas em direções independentes.

*Um determinante pequeno, sozinho, basta para quantificar o condicionamento?* Não. O determinante depende da escala das equações: multiplicar uma linha por 1000 (por exemplo, trocar N por mN numa equação) multiplica o determinante por 1000 e não altera a dificuldade do problema. Em geral $`\det(cA) = c^n \det A`$, mas $`\text{cond}(cA) = \text{cond}(A)`$. Já o número de condição não depende das unidades. Neste problema particular, as colunas são vetores unitários, então o determinante pequeno acompanha de fato o mau condicionamento (veja a coluna $`\text{cond}_\infty`$ da tabela 9.2), mas isso **não vale para qualquer matriz**.

**2 e 8) Sensibilidade às cargas, e por que a troca de linhas não a remove.**
A tabela 9.2 mostra que o efeito depende da **direção** da perturbação. Na configuração C, +0,01 N na componente horizontal produz $`\Delta F = 57{,}3`$ N (amplificação de 5730 vezes), enquanto +0,01 N na componente vertical produz só 0,02 N (amplificação de 2). Isso é coerente com a física: as duas barras são quase verticais, então compartilham facilmente uma carga vertical, mas para equilibrar uma carga horizontal com barras quase verticais seriam necessários esforços enormes. O número de condição ($`1{,}1\times10^4`$) é o **pior caso** possível; a perturbação vertical pedida no enunciado não aciona esse pior caso, e por isso acrescentamos a horizontal como comparação.

A troca de linhas **não remove essa sensibilidade** porque pivoteamento só **permuta as equações**. Permutar linhas não altera a matriz em essência: o número de condição na norma infinito é o mesmo antes e depois da troca, e a solução exata do sistema é a mesma. A sensibilidade vem da **geometria** (barras quase paralelas), não da ordem em que as equações são processadas.

**b) Quais linhas foram escolhidas como pivô em cada cenário? Por quê?**
Nos dois cenários, na coluna 1 foi escolhida a **linha 2** (troca $`L_1 \leftrightarrow L_2`$): $`\lvert\cos\theta_1\rvert`$ é o maior elemento da coluna ($`0{,}966`$ no A e $`\approx 1`$ no C), contra $`\sin\theta_1 = 0{,}259`$ no A e $`1{,}7\times10^{-4}`$ no C. Nas colunas 2, 3 e 4 o pivô foi a própria diagonal (sem troca). O critério "maior valor absoluto" evita dividir por um $`\sin\theta_1`$ minúsculo e, com isso, evita multiplicadores gigantes (5730 no cenário C).

**c) O pivoteamento alterou o sistema físico ou só a ordem de processamento?**
Só a ordem. Cada linha de $`A`$ é uma equação de equilíbrio; trocar duas linhas troca a ordem em que as equações são resolvidas, mas o sistema e a solução são os mesmos. Por isso, nos dois métodos, as forças calculadas coincidem com $`F_{ref}`$.

**d) Um resíduo pequeno garante forças próximas das exatas em um problema mal condicionado?**
Não. O erro da solução satisfaz $`\lVert x - \hat{x} \rVert \le \lVert A^{-1} \rVert \, \lVert r \rVert`$. Se $`\lVert A^{-1} \rVert`$ é grande (problema mal condicionado), um resíduo pequeno pode corresponder a um erro grande. Para a configuração C, o sub-bloco 2x2 tem $`\lVert A_2^{-1} \rVert_\infty \approx 5{,}7\times10^3`$, de modo que um resíduo de $`10^{-3}`$ N é compatível com um erro de até alguns newtons. É um **limite superior**, não uma garantia de que o erro seja grande. Em precisão dupla, os resíduos e os erros do cenário C ficaram ambos minúsculos (resíduo 4,6e-12 e erro 6,3e-11); o mau condicionamento só aparece quando há erro de arredondamento grande (precisão reduzida) ou perturbação nos dados.

**e) Qual a diferença entre estabilidade do algoritmo e condicionamento do problema?**
Condicionamento é propriedade do **problema** (quanto a resposta exata varia com os dados), e nenhum algoritmo consegue evitá-lo. Estabilidade é propriedade do **algoritmo** (se ele acrescenta erro além do inevitável). Os resultados mostram os dois efeitos separados:
- *Estabilidade:* no cenário A com 6 algarismos, o pivoteamento reduziu o erro de $`8{,}0\times10^{-4}`$ para $`1{,}0\times10^{-4}`$ N.
- *Condicionamento:* no cenário C, com 4 algarismos, **os dois métodos falham** (erros de 20,0 e 22,7 N para forças de ordem 100 N), e com 6 algarismos ainda restam 0,27 e 0,21 N. O pivoteamento **não resolveu** o cenário C: o segundo pivô é $`1{,}7\times10^{-4}`$ nos dois métodos, porque a própria eliminação da coluna 1 o produz e não há linha melhor para trocar. Essa é a assinatura de um problema mal condicionado.

**f) O que ocorreria se $`\theta_1 = \theta_2`$ exatamente?**
As colunas 1 e 2 de $`A`$ ficam idênticas, o determinante é zero e a matriz é singular: só a soma $`F_1 + F_2`$ (projetada nos eixos) fica determinada, e há infinitas combinações possíveis. Fisicamente, duas barras sobrepostas formam uma estrutura hiperestática, e o equilíbrio sozinho não determina como cada uma carrega. O programa detecta pivô nulo na coluna 2 e interrompe (ver "Caso limite" em `resultados_barras.txt`).

**9) Contagem de FLOPs.**
Ingênua e pivoteamento fazem 65 mult/div + 50 soma/sub = 115 operações. O pivoteamento só adiciona comparações e trocas, que não contam como FLOPs.

## 11. Validação metodológica

**a) Valores do enunciado (05a).** As cinco concentrações coincidem com as do enunciado dentro da precisão de 4 casas decimais (diferença máxima $`3{,}4\times10^{-5}`$).

**b) Resíduo.** $`\lVert r \rVert_\infty = 7{,}1\times10^{-15}`$ (05a) e $`\le 2{,}8\times10^{-14}`$ (05b, cenário A).

**c) Balanço global de massa (05a).** Entram 210 mg/min ($`5 \cdot 10 + 8 \cdot 20`$) e saem 210 mg/min ($`11 \cdot c_4 + 2 \cdot c_5`$). Esse balanço usa só a conservação de massa, não o sistema resolvido, então é uma verificação independente.

**d) Solução de referência (05b).** O vetor $`F_{ref} = (100, -80, 20, 35, 15)`$ N é recuperado com erro $`\le 6{,}3\times10^{-11}`$ N. Como $`F_{ref}`$ nunca é fornecido ao algoritmo, a recuperação valida a implementação.

**e) FLOPs.** A contagem feita pelo programa (115) coincide com a fórmula analítica $`(4n^3 + 9n^2 - 7n)/6`$.

**f) Concordância entre os dois métodos.** A eliminação ingênua e a com pivoteamento chegam à mesma solução nos cenários A e C (diferença na ordem de $`10^{-11}`$ N).

**g) Limitações observadas e documentadas.** (i) O pivoteamento não removeu a sensibilidade do cenário C. (ii) A perturbação vertical na configuração C **não** é amplificada (fator 2), pois as barras quase verticais suportam bem cargas verticais; a horizontal é (fator 5730). (iii) Com 4 algarismos, o pivoteamento deu erro ligeiramente maior que a eliminação ingênua no cenário C (22,7 contra 20,0 N): as diferenças entre os dois nesse regime são do mesmo tamanho do ruído de arredondamento, então não há vantagem sistemática.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulos sobre sistemas de equações algébricas lineares: eliminação de Gauss, pivoteamento e condicionamento.)
- TREFETHEN, Lloyd N.; BAU III, David. *Numerical linear algebra*. Philadelphia: SIAM, 1997. (Condicionamento, eliminação gaussiana, pivoteamento e estabilidade.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Condicionamento e Pivoteamento Parcial em uma Estrutura de Barras*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Eliminação Gaussiana Ingênua em uma Rede de Reatores de Mistura*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
