# Atividade Prática 06 - Inversão Matricial por Decomposição LU (Flexibilidade de uma Estrutura de Molas)

> Atividade prática proposta em aula para treinar a decomposição LU. Não é um PPC.

## 1. Resumo operacional

Em uma estrutura linear formada por nós ligados por molas, o equilíbrio estático é $`F = K\,u`$: a matriz de rigidez $`K`$ [N/m] relaciona os deslocamentos dos nós $`u`$ às forças externas $`F`$. A **matriz de flexibilidade** (ou de complacência) é a inversa

```math
C = K^{-1}, \qquad u = C\,F \qquad [C] = \text{m/N}
```

O programa calcula $`C`$ **sem rotina pronta de inversão ou fatoração**: fatora $`K = LU`$ **uma única vez** e, para cada coluna $`e_j`$ da identidade, resolve dois sistemas triangulares ($`L y = e_j`$ e $`U c_j = y`$). O vetor $`c_j`$ é a coluna $`j`$ da inversa. Depois, usa $`C`$ para obter deslocamentos, verifica o resultado e investiga duas situações extras: uma mola muito macia e uma estrutura sem apoios.

Dados do problema:

| Sistema | Molas (N/m) | Carregamento (N) |
|---|---|---|
| 2 graus de liberdade (Parte 1) | $`k_0 = 1000,\ k_1 = 500,\ k_2 = 1000`$ | - |
| 5 graus de liberdade (Parte 2) | $`k_0 = 1200,\ k_1 = 800,\ k_2 = 1500,\ k_3 = 1000,\ k_4 = 1800,\ k_5 = 900`$ | $`F = (0, 100, 0, -50, 25)`$ |

Resultado principal: $`u = (42{,}735;\ 106{,}838;\ 74{,}359;\ 25{,}641;\ 26{,}353)`$ mm, com erro de $`K\,C`$ em relação à identidade de $`6{,}7\times10^{-16}`$.

## 2. Fundamentação matemática

**Matriz de rigidez.** Para uma cadeia de $`n`$ nós móveis e $`n+1`$ molas $`k_0, \dots, k_n`$ (as extremidades ligadas a paredes fixas), a mola $`k_j`$ liga o nó $`j`$ ao nó $`j+1`$ (e $`k_0`$, $`k_n`$ ligam os nós das pontas às paredes). Cada nó "sente" as duas molas ligadas a ele:

```math
K_{ii} = k_{i-1} + k_i, \qquad K_{i,i+1} = K_{i+1,i} = -k_i
```

Com os dados do sistema de 5 graus de liberdade (e nós numerados a partir de 1),

```math
K = \begin{pmatrix} 2000 & -800 & 0 & 0 & 0 \\ -800 & 2300 & -1500 & 0 & 0 \\ 0 & -1500 & 2500 & -1000 & 0 \\ 0 & 0 & -1000 & 2800 & -1800 \\ 0 & 0 & 0 & -1800 & 2700 \end{pmatrix} \text{ N/m}
```

**Decomposição LU.** $`K = LU`$, com $`L`$ triangular inferior de diagonal 1 e $`U`$ triangular superior. Os elementos abaixo da diagonal de $`L`$ são os multiplicadores da eliminação de Gauss: $`L_{ik} = U_{ik}/U_{kk}`$, e a linha $`k`$ multiplicada por esse fator é subtraída da linha $`i`$ de $`U`$.

**Inversão coluna a coluna.** Como $`K C = I`$, a coluna $`j`$ de $`C`$ resolve $`K c_j = e_j`$. Com $`K = LU`$:

```math
L\,y_j = e_j \ \ (\text{substituição progressiva}), \qquad U\,c_j = y_j \ \ (\text{substituição regressiva})
```

```math
y_i = e_i - \sum_{j<i} L_{ij}\,y_j, \qquad c_n = \frac{y_n}{U_{nn}}, \quad c_i = \frac{y_i - \sum_{j>i} U_{ij}\,c_j}{U_{ii}}
```

**Custo.** A fatoração custa cerca de $`n^3/3`$ multiplicações e é feita **uma vez** (para $`n = 5`$, são 40 multiplicações/divisões). Cada coluna da inversa custa cerca de $`n^2`$. Refazer a eliminação completa para cada coluna custaria cerca de $`n \cdot n^3/3`$.

**Inversa analítica 2x2** (usada para validação):

```math
C = \frac{1}{\det K}\begin{pmatrix} k_1 + k_2 & k_1 \\ k_1 & k_0 + k_1 \end{pmatrix}, \qquad \det K = (k_0 + k_1)(k_1 + k_2) - k_1^2
```

![Matriz de flexibilidade e resposta a uma força unitária em cada nó](outputs/flexibilidade.png)

## 3. Algoritmo implementado

1. `montar_matriz_rigidez` monta $`K`$ a partir da lista de constantes das molas.
2. `decomposicao_lu` copia $`K`$ para $`U`$, começa $`L`$ como identidade e, para cada coluna $`k`$ e linha $`i > k`$: calcula `fator = U[i][k] / U[k][k]`, guarda em `L[i][k]`, atualiza a linha $`i`$ de $`U`$ e zera `U[i][k]`. Se algum pivô for nulo (critério relativo à escala de $`K`$), devolve `None`.
3. `inversa_por_lu` chama `decomposicao_lu` **uma única vez**. Depois, para cada coluna da identidade, usa `substituicao_progressiva` e `substituicao_regressiva` e grava o resultado na coluna correspondente de $`C`$.
4. `main.py` verifica $`L U = K`$, $`K C = I`$ e a simetria de $`C`$, calcula $`u = C F`$ e confere com $`K u = F`$.

Não há troca de linhas: para matrizes de rigidez de cadeias de molas com apoio, os pivôs são positivos, então a fatoração existe sem pivoteamento. Se aparecer pivô nulo (estrutura sem apoio), o programa avisa em vez de dividir por zero.

## 4. Organização da pasta

```
06_Inversao_Matricial_LU/
├── README.md              Este arquivo
├── main.py                Script principal: Partes 1 e 2, deslocamentos e questões (f) e (g)
├── problema_molas.py      Dados das molas e montagem de K; sem método numérico
├── decomposicao_lu.py     Decomposição LU, substituições, inversa e produtos (genérico)
├── graficos.py            Gera a figura de outputs/ (usa matplotlib)
└── outputs/
    ├── resultados.txt     Relatório gerado pelo main.py
    └── flexibilidade.png  Figura: mapa de C e colunas de C
```

## 5. Dicionário de variáveis

### `problema_molas.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `constantes_molas_2gdl` | $`[k_0, k_1, k_2]`$ do sistema de 2 graus de liberdade | N/m | lista de float |
| `constantes_molas_5gdl` | $`[k_0, \dots, k_5]`$ do sistema de 5 graus de liberdade | N/m | lista de float |
| `carregamento` | vetor de forças $`F`$ do sistema de 5 graus de liberdade | N | lista de float |
| `constantes_molas` | argumento de `montar_matriz_rigidez`: constantes das $`n+1`$ molas | N/m | lista de float |
| `n` | número de nós móveis (graus de liberdade) | - | int |
| `matriz_rigidez` | matriz $`K`$ montada | N/m | lista de listas |
| `i` | índice do nó | - | int |

### `decomposicao_lu.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `matriz` | matriz a fatorar ($`K`$); não é modificada | N/m | lista de listas |
| `tolerancia_pivo` | pivô é nulo se $`\lvert \text{pivô} \rvert \le \text{tol} \cdot \max\lvert K_{ij} \rvert`$ | - | float |
| `n` | dimensão da matriz | - | int |
| `L`, `U` | fatores da decomposição | -, N/m | lista de listas |
| `maior_elemento`, `limite_pivo` | maior $`\lvert K_{ij} \rvert`$ e limite abaixo do qual o pivô é nulo | N/m | float |
| `k`, `i`, `j` | coluna do pivô, linha eliminada e coluna atualizada | - | int |
| `fator` | multiplicador $`U_{ik}/U_{kk}`$ | - | float |
| `vetor` | lado direito das substituições | - | lista de float |
| `y`, `x` | soluções de $`L y = e_j`$ e $`U x = y`$ | - | lista de float |
| `soma` | acumulador das substituições | - | float |
| `coluna` | índice $`j`$ da coluna da identidade em uso | - | int |
| `e` | coluna $`e_j`$ da identidade | - | lista de float |
| `inversa` | matriz $`C = K^{-1}`$ em construção | m/N | lista de listas |
| `A`, `B`, `resultado` | argumentos e resultado de `produto_matrizes` e `erro_maximo_entre` | - | lista de listas |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `tolerancia_pivo` | tolerância relativa de pivô nulo, $`10^{-12}`$ | - | float |
| `indice_mola_macia` | mola reduzida na questão (f): $`k_3`$ (índice 3) | - | int |
| `fator_mola_macia` | fração da rigidez que a mola mantém (1%) | - | float |
| `k0`, `k1`, `k2` | molas da Parte 1 | N/m | float |
| `matriz_k`, `matriz_c`, `matriz_l`, `matriz_u` | $`K`$, $`C`$, $`L`$ e $`U`$ | N/m, m/N, -, N/m | lista de listas |
| `a`, `b`, `d`, `determinante` | elementos e determinante da $`K`$ 2x2, usados na inversa analítica | N/m | float |
| `inversa_analitica` | $`C`$ da Parte 1 pela fórmula fechada | m/N | lista de listas |
| `deslocamentos` | $`u = C F`$ | m | lista de float |
| `forcas_recalculadas`, `residuo_forcas` | $`K u`$ e $`\max\lvert K u - F \rvert`$ | N | lista, float |
| `constantes_macias` | molas com $`k_3`$ reduzida | N/m | lista de float |
| `c_original`, `c_macia` | $`C`$ antes e depois de amolecer $`k_3`$ | m/N | lista de listas |
| `constantes_livres`, `matriz_livre` | molas com $`k_0 = k_5 = 0`$ e a $`K`$ correspondente | N/m | lista, lista de listas |
| `relatorio`, `texto_relatorio` | linhas e texto do relatório | - | lista de str, str |
| `pasta_do_script`, `pasta_de_saida` | caminhos para salvar em `outputs/` | - | str |

### `graficos.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `c_em_mm` | $`C`$ convertida de m/N para mm/N | mm/N | lista de listas |
| `nos` | numeração dos nós, de 1 a $`n`$ | - | lista de int |
| `figura`, `eixo_mapa`, `eixo_colunas`, `imagem` | objetos do matplotlib | - | objetos |
| `deslocamentos` | coluna $`j`$ de $`C`$ em mm | mm | lista de float |

## 6. Dependências e bibliotecas

- `main.py`, `problema_molas.py` e `decomposicao_lu.py`: apenas a biblioteca padrão do Python 3 (`os`). Nenhum pacote precisa ser instalado, e **nenhuma rotina pronta de fatoração ou inversão** é usada.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. As constantes das molas e o carregamento ficam no início de `problema_molas.py`; a tolerância e os parâmetros da questão (f) ficam no início de `main.py`.

**Saídas:**
- Console e `outputs/resultados.txt`: $`K`$, $`C`$ (2x2 e 5x5), $`L`$, $`U`$, verificações, deslocamentos, questão (f) e questão (g).
- `outputs/flexibilidade.png`: figura gerada por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `06_Inversao_Matricial_LU`:

```bash
python main.py       # resolve e gera outputs/resultados.txt
python graficos.py   # gera a figura em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python Atividades_Praticas/06_Inversao_Matricial_LU/main.py`); as saídas são sempre salvas na pasta `outputs/` desta atividade.

## 9. Resultados

**Parte 1 (2 graus de liberdade).** $`K = \begin{pmatrix} 1500 & -500 \\ -500 & 1500 \end{pmatrix}`$ N/m e

```math
C = \begin{pmatrix} 7{,}5\times10^{-4} & 2{,}5\times10^{-4} \\ 2{,}5\times10^{-4} & 7{,}5\times10^{-4} \end{pmatrix} \text{ m/N}
```

A diferença entre a inversa por LU e a analítica é $`0`$, e $`K C = I`$ com erro $`0`$.

**Parte 2 (5 graus de liberdade).** Matriz de flexibilidade (m/N):

| | $`j=1`$ | $`j=2`$ | $`j=3`$ | $`j=4`$ | $`j=5`$ |
|---|---|---|---|---|---|
| $`i=1`$ | 7,0513e-04 | 5,1282e-04 | 4,1026e-04 | 2,5641e-04 | 1,7094e-04 |
| $`i=2`$ | 5,1282e-04 | 1,2821e-03 | 1,0256e-03 | 6,4103e-04 | 4,2735e-04 |
| $`i=3`$ | 4,1026e-04 | 1,0256e-03 | 1,3538e-03 | 8,4615e-04 | 5,6410e-04 |
| $`i=4`$ | 2,5641e-04 | 6,4103e-04 | 8,4615e-04 | 1,1538e-03 | 7,6923e-04 |
| $`i=5`$ | 1,7094e-04 | 4,2735e-04 | 5,6410e-04 | 7,6923e-04 | 8,8319e-04 |

Os fatores $`L`$ e $`U`$ completos estão em [`outputs/resultados.txt`](outputs/resultados.txt). As verificações são: $`\lVert L U - K \rVert_{\max} = 0`$, $`\lVert K C - I \rVert_{\max} = 6{,}66\times10^{-16}`$ e erro de simetria $`1{,}08\times10^{-19}`$ m/N.

**Deslocamentos** para $`F = (0, 100, 0, -50, 25)`$ N:

| Nó | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| $`u`$ (mm) | 42,735 | 106,838 | 74,359 | 25,641 | 26,353 |

Conferência: $`\lVert K u - F \rVert_{\max} = 2{,}84\times10^{-14}`$ N.

**Questão (f), mola $`k_3`$ reduzida de 1000 para 10 N/m:**

| Elemento | $`C_{11}`$ | $`C_{22}`$ | $`C_{33}`$ | $`C_{44}`$ | $`C_{55}`$ |
|---|---|---|---|---|---|
| Razão (nova / original) | 1,17 | 1,59 | 1,98 | 1,42 | 1,24 |

## 10. Questões para discussão

Respostas às questões do enunciado, com base nos resultados acima.

**a) Qual é a diferença física entre a matriz de rigidez $`K`$ e a de flexibilidade $`C`$?**
$`K`$ responde à pergunta "que forças preciso aplicar para produzir certos deslocamentos?" (unidade N/m). $`C`$ responde à pergunta inversa, "que deslocamentos uma força produz?" (unidade m/N). Uma estrutura rígida tem $`K`$ grande e $`C`$ pequena, e uma estrutura macia tem o contrário. Como $`C = K^{-1}`$, as duas descrevem a mesma estrutura de pontos de vista opostos.

**b) O que representa fisicamente a coluna $`j`$ de $`C`$?**
Os deslocamentos de **todos** os nós quando se aplica uma força unitária (1 N) **somente** no nó $`j`$. O elemento $`C_{ij}`$ é o deslocamento do nó $`i`$ causado por 1 N aplicado no nó $`j`$. Na Parte 1, por exemplo, $`C_{11} = 0{,}75`$ mm/N é o deslocamento do nó 1 ao puxá-lo diretamente, e $`C_{21} = 0{,}25`$ mm/N é quanto o nó 2 é arrastado, através da mola $`k_1`$, pela mesma força. A figura `flexibilidade.png` (painel direito) mostra essas colunas para o sistema de 5 nós.

**c) Por que não é necessário repetir a decomposição LU para cada coluna da inversa?**
Porque $`L`$ e $`U`$ dependem **só de $`K`$**, e o que muda de uma coluna para outra é apenas o lado direito $`e_j`$. A eliminação de Gauss age sobre a matriz; o lado direito só passa pelas duas substituições triangulares. No código, `decomposicao_lu` é chamada uma vez dentro de `inversa_por_lu`, e o laço sobre as colunas só chama as substituições.

**d) Qual é a vantagem computacional de reutilizar $`L`$ e $`U`$?**
A parte cara é a fatoração, de cerca de $`n^3/3`$ operações. Cada coluna adicional custa só cerca de $`n^2`$ (duas substituições triangulares). O custo total da inversa fica em torno de $`4n^3/3`$, em vez de cerca de $`n \cdot n^3/3`$ se a eliminação fosse refeita para cada coluna, uma economia de aproximadamente um fator $`n/4`$ para $`n`$ grande. Para $`n = 5`$ a diferença é pequena (a fatoração faz 40 multiplicações/divisões), mas o princípio é o que importa em sistemas grandes.

**e) Por que $`C`$ deve ser simétrica?**
Matematicamente, $`K`$ é simétrica ($`K_{ij} = K_{ji}`$, pois a mola entre dois nós atua igualmente em ambos), e a inversa de uma matriz simétrica é simétrica: $`(K^{-1})^T = (K^T)^{-1} = K^{-1}`$. Fisicamente, $`C_{ij} = C_{ji}`$ significa que o deslocamento do nó $`i`$ causado por uma força unitária no nó $`j`$ é igual ao deslocamento do nó $`j`$ causado por uma força unitária no nó $`i`$ (reciprocidade de Maxwell-Betti). Numericamente, o maior erro de simetria foi $`1{,}08\times10^{-19}`$ m/N, que é ruído de arredondamento (cerca de $`10^{-16}`$ do valor dos elementos).

**f) Se uma das molas se tornar muito pouco rígida, o que se espera nos elementos de $`C`$?**
Esperam-se **dois efeitos**, e os dois aparecem nos resultados ao reduzir $`k_3`$ (que liga os nós 3 e 4) de 1000 para 10 N/m:
- A flexibilidade **aumenta** nos elementos dentro de cada lado da mola macia: a diagonal cresce de 17% ($`C_{11}`$) a 98% ($`C_{33}`$), e termos como $`C_{12}`$ e $`C_{13}`$ também crescem, pois os nós ficam menos amarrados ao apoio do outro lado. O maior aumento ocorre no nó 3, que fica ao lado da mola macia.
- O **acoplamento** entre os dois lados praticamente desaparece: os elementos $`C_{ij}`$ com $`i \le 3 < j`$ (por exemplo $`C_{34}`$, de $`8{,}46\times10^{-4}`$ para $`4{,}39\times10^{-5}`$) caem todos para 5,2% do valor original. Uma mola quase sem rigidez transmite quase nenhuma força, e a estrutura se comporta como dois subsistemas quase independentes (nós 1 a 3 presos à parede esquerda e nós 4 e 5 presos à direita).

No limite $`k_3 \to 0`$, o acoplamento é nulo, e a estrutura se divide em duas.

**g) Se todas as restrições às extremidades fossem removidas, seria possível inverter a matriz de rigidez?**
Não. Com $`k_0 = k_5 = 0`$, a soma de cada linha de $`K`$ é zero, o que significa $`K\,(1,1,1,1,1)^T = 0`$: a matriz tem um vetor não nulo no núcleo e, portanto, é **singular** ($`\det K = 0`$). Fisicamente, sem apoios a estrutura inteira pode se **deslocar como corpo rígido** (todos os nós com o mesmo deslocamento) sem alongar nenhuma mola, ou seja, sem gerar força. O equilíbrio estático só seria possível com $`\sum F_i = 0`$, e mesmo assim os deslocamentos ficariam definidos só a menos de uma constante: não há solução única, e $`C`$ não existe. O programa reproduz isso: a decomposição LU encontra um pivô nulo e avisa que $`K`$ é singular (ver `outputs/resultados.txt`).

**h) Depois de conhecida $`C`$, qual é a vantagem de usá-la com muitos carregamentos?**
Cada novo carregamento exige apenas o produto $`u = C F`$, que custa cerca de $`n^2`$ operações, **sem refazer a eliminação**. Além disso, $`C`$ permite ler diretamente a influência de cada nó sobre os outros (cada coluna é a resposta a uma força unitária) e, por linearidade, combinar essas respostas (superposição). Uma ressalva honesta: se apenas for preciso resolver vários carregamentos, guardar $`L`$ e $`U`$ e aplicar as duas substituições também custa cerca de $`n^2`$ por carregamento e dispensa calcular a inversa inteira. A inversa compensa quando se quer a matriz de influência completa.

## 11. Validação metodológica

**a) Solução analítica (2x2).** A inversa por LU coincide com $`\frac{1}{\det K}\begin{pmatrix} k_1+k_2 & k_1 \\ k_1 & k_0+k_1 \end{pmatrix}`$, com diferença máxima $`0`$.

**b) Decomposição.** $`\lVert L U - K \rVert_{\max} = 0`$ para o sistema de 5 graus de liberdade (os elementos de $`K`$ são inteiros, e a fatoração de uma matriz tridiagonal acumula pouco arredondamento).

**c) Identidade.** $`\lVert K C - I \rVert_{\max} = 6{,}66\times10^{-16}`$, da ordem do arredondamento de precisão dupla.

**d) Simetria.** $`\lVert C - C^T \rVert_{\max} = 1{,}08\times10^{-19}`$ m/N.

**e) Deslocamentos.** $`K u`$ reproduz $`F`$ com erro de $`2{,}84\times10^{-14}`$ N.

**f) Coerência física.** Todos os elementos de $`C`$ são positivos (uma força em qualquer nó empurra todos os nós no mesmo sentido, porque a cadeia está presa a paredes), e em cada coluna o maior elemento está na diagonal (o nó em que a força é aplicada é o que mais se desloca).

**g) Caso singular.** A estrutura sem apoios é rejeitada pelo programa com mensagem clara, como previsto pela teoria (questão g).

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulo sobre decomposição LU e inversa de matriz.)
- TREFETHEN, Lloyd N.; BAU III, David. *Numerical linear algebra*. Philadelphia: SIAM, 1997. (Fatoração LU e inversão de matrizes.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Inversão Matricial por Decomposição LU. Aplicação à Flexibilidade de uma Estrutura de Molas*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
