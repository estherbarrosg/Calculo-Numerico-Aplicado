# PPC 4 - Aclive Máximo (Gradiente Descendente) para Otimizar os Aquecedores de uma Barra

> Programa Para Casa #4 de Cálculo Numérico Aplicado (ENM0227). Otimização multidimensional sem restrições pelo **método do aclive máximo com passo ótimo**; o modelo térmico é resolvido com o **algoritmo de Thomas**. A parte teórica (aclive máximo em uma função de duas variáveis) está na APC4, em [`docs/APC4_Esther_Barros_Gomes.pdf`](docs/APC4_Esther_Barros_Gomes.pdf).

## 1. Resumo operacional

Uma barra metálica de 30 cm é aquecida por $`N = 20`$ aquecedores elétricos independentes, um em cada volume de controle. A barra perde calor por convecção lateral para o ambiente e tem as extremidades isoladas. Deseja-se escolher as 20 potências $`Q_i`$ para que a temperatura se aproxime de um perfil desejado $`T_d(x)`$ (um "sino" centrado na barra, com 60 K acima do ambiente), **sem exigir potências excessivas**. Como as temperaturas dependem linearmente das potências, a função objetivo é uma quadrática em $`Q \in \mathbb{R}^{20}`$, e a solução é obtida pelo aclive máximo com o passo que minimiza exatamente $`J`$ ao longo de cada direção.

![Esquema da barra com 20 aquecedores e do perfil de temperatura desejado](docs/esquema_barra.png)

*Figura 1: barra dividida em 20 volumes, cada um com um aquecedor de potência $`Q_i`$, convecção lateral e extremidades isoladas. Acima, o perfil de temperatura desejado nos centros dos volumes.*

O programa:

1. resolve o sistema térmico com Thomas e faz o **teste obrigatório** $`Q = 0 \Rightarrow T_i = T_\infty`$;
2. confere o gradiente analítico por **diferenças finitas centrais**;
3. otimiza para $`\lambda = 0{,}001`$; $`0{,}02`$ e $`0{,}2`$ (sem ajuste manual entre os casos);
4. entrega $`Q^*`$, $`J(Q^{(0)})`$, $`J(Q^*)`$, $`\lVert\nabla J(Q^*)\rVert_2`$ e o número de iterações do caso base;
5. faz verificações extras que sustentam as respostas do item 12 (acoplamento entre volumes, direção de descida, condicionamento da Hessiana, otimalidade, simetria).

Dados do problema (Tabela 3 do enunciado):

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Comprimento da barra | $`L`$ | 0,30 | m |
| Condutividade térmica | $`k`$ | 50 | W/(m·K) |
| Área da seção transversal | $`A_c`$ | $`1{,}0 \times 10^{-4}`$ | m² |
| Perímetro da seção | $`P`$ | 0,040 | m |
| Coeficiente convectivo lateral | $`h`$ | 20 | W/(m²·K) |
| Temperatura ambiente | $`T_\infty`$ | 25 | °C |
| Número de volumes/aquecedores | $`N`$ | 20 | - |
| Escala de temperatura | $`\Delta T_{ref}`$ | 60 | K |
| Escala de potência | $`Q_{ref}`$ | 1 | W |
| Peso da penalização (caso base) | $`\lambda`$ | 0,02 | - |
| Tolerância (norma do gradiente) e limite de iterações | - | $`10^{-6}`$ e 10 000 | - |

## 2. Fundamentação matemática

### Modelo térmico

A barra é dividida em $`N`$ volumes de largura $`\Delta x = L/N`$, com temperatura $`T_i`$ no centro $`x_i = (i - \tfrac12)\Delta x`$. O balanço de energia em regime permanente, entre condução, convecção lateral e aquecimento, dá, com as condutâncias

```math
G = \frac{k A_c}{\Delta x} \;\;(\text{condução entre volumes}), \qquad C = h P \Delta x \;\;(\text{convecção de cada volume})
```

as equações

```math
\begin{aligned}
(G + C)\,T_1 - G\,T_2 &= Q_1 + C T_\infty\\
-G\,T_{i-1} + (2G + C)\,T_i - G\,T_{i+1} &= Q_i + C T_\infty, \quad 2 \le i \le N-1\\
-G\,T_{N-1} + (G + C)\,T_N &= Q_N + C T_\infty
\end{aligned}
```

ou $`A\,T = Q + C T_\infty \mathbf{1}`$, com $`A`$ tridiagonal, simétrica e definida positiva (todos os autovalores são $`\mu_j = C + 2G\,(1 - \cos(j\pi/N))`$, $`j = 0, \dots, N-1`$, positivos porque $`C > 0`$). Para os dados: $`\Delta x = 0{,}015`$ m, $`G = 0{,}3333`$ W/K e $`C = 0{,}0120`$ W/K.

### Função objetivo e gradiente

Com $`r = T - T_d`$ (resíduos térmicos), as escalas $`\Delta T_{ref}`$ e $`Q_{ref}`$ tornam cada termo adimensional:

```math
J(Q) = \frac{r^T r}{2\,\Delta T_{ref}^2} + \frac{\lambda\, Q^T Q}{2\,Q_{ref}^2}
```

Como $`T(Q) = A^{-1}(Q + C T_\infty \mathbf{1})`$, a matriz de sensibilidades é $`\partial T/\partial Q = A^{-1}`$ (simétrica). Pela regra da cadeia:

```math
g = \nabla J(Q) = A^{-1}\frac{r}{\Delta T_{ref}^2} + \frac{\lambda}{Q_{ref}^2} Q = p + \frac{\lambda}{Q_{ref}^2} Q, \qquad A\,p = \frac{r}{\Delta T_{ref}^2}
```

O vetor $`p`$ é só uma variável auxiliar: o programa o obtém resolvendo **um segundo sistema com a mesma matriz $`A`$**, sem calcular $`A^{-1}`$.

### Aclive máximo com passo ótimo

A atualização é $`Q^{(m+1)} = Q^{(m)} - \alpha_m\, g^{(m)}`$. Como $`J`$ é quadrática, $`\varphi(\alpha) = J(Q - \alpha g)`$ é uma parábola, e $`\varphi'(\alpha) = 0`$ dá o passo ótimo exato

```math
\alpha = \frac{g^T g}{g^T H g}, \qquad H = \frac{A^{-2}}{\Delta T_{ref}^2} + \frac{\lambda}{Q_{ref}^2} I
```

Com $`z = A^{-1} g`$ (um terceiro sistema com Thomas), $`g^T H g = \dfrac{z^T z}{\Delta T_{ref}^2} + \dfrac{\lambda\, g^T g}{Q_{ref}^2}`$, e portanto

```math
\alpha = \frac{g^T g}{\dfrac{z^T z}{\Delta T_{ref}^2} + \dfrac{\lambda\, g^T g}{Q_{ref}^2}}
```

Essa expressão só vale porque a Hessiana $`H`$ é **constante** (função quadrática). Para funções não quadráticas seria preciso uma busca linear em $`\varphi(\alpha)`$, por razão áurea ou interpolação quadrática (veja a [Atividade Prática 07](../Atividades_Praticas/07_Otimizacao_Isolamento_Termico)).

### Hessiana e velocidade de convergência

$`H`$ é simétrica, com os mesmos autovetores de $`A`$ e autovalores $`h_j = \dfrac{1}{\mu_j^2\,\Delta T_{ref}^2} + \dfrac{\lambda}{Q_{ref}^2}`$. Todos são positivos (para qualquer $`\lambda \ge 0`$), então $`J`$ é estritamente convexa e tem um único mínimo, que é global. O aclive máximo converge mais devagar quanto maior o **número de condição** $`\kappa(H) = h_{max}/h_{min}`$: o menor autovalor vale $`1{,}55 \times 10^{-4} + \lambda`$ e o maior vale $`1{,}93 + \lambda`$. O termo $`\lambda`$ **melhora o condicionamento** (veja a tabela da seção 10). Os autovalores de $`A`$ e de $`H`$ vêm da fórmula fechada acima; conferi por cálculo numérico independente, fora do repositório (diferença máxima de $`7 \times 10^{-16}`$ nos autovalores de $`A`$).

## 3. Algoritmo implementado

1. `preparar_sistema`: verifica os dados, monta $`A`$ (vetores $`e`$, $`f`$, $`g`$) e faz a decomposição $`LU`$ de Thomas **uma única vez**.
2. Parte de $`Q = 0`$. Em cada iteração (`gradiente_descendente`):
   1. $`T`$: resolve $`A\,T = Q + C T_\infty \mathbf{1}`$ (substituições de Thomas);
   2. $`r = T - T_d`$ e $`J(Q)`$;
   3. $`p`$: resolve $`A\,p = r/\Delta T_{ref}^2`$; $`g = p + \lambda Q/Q_{ref}^2`$;
   4. registra $`J`$ e $`\lVert g \rVert_2`$; se $`\lVert g \rVert_2 < 10^{-6}`$, **para** (convergiu); se atingiu 10 000 iterações, para e informa que não convergiu;
   5. $`z`$: resolve $`A\,z = g`$; $`\alpha = g^T g / (z^T z/\Delta T_{ref}^2 + \lambda\, g^T g/Q_{ref}^2)`$;
   6. $`Q \leftarrow Q - \alpha\, g`$.
3. Cada iteração custa três substituições de Thomas ($`O(N)`$ cada); a matriz $`A`$ não é refatorada.

## 4. Organização da pasta

```
PPC_04_Aclive_Maximo_Barra/
├── README.md                    Este arquivo
├── main.py                      Script principal: testes, otimização para cada lambda, verificações e relatório
├── problema_barra.py            Dados do problema, malha e perfil desejado; sem método numérico
├── modelo_termico.py            Matriz A, temperaturas, função objetivo e gradiente
├── gradiente_descendente.py     Aclive máximo com passo ótimo
├── algoritmo_thomas.py          Algoritmo de Thomas (cópia do usado no PPC3; genérico)
├── operacoes_vetoriais.py       Produto escalar e norma euclidiana
├── graficos.py                  Gera as figuras de outputs/ (usa matplotlib)
├── docs/
│   ├── APC4_Esther_Barros_Gomes.pdf   Parte teórica (APC4) resolvida
│   └── esquema_barra.png              Esquema do problema (Figura 1 deste README)
└── outputs/
    ├── resultados.txt                 Relatório gerado pelo main.py
    ├── solucoes_por_lambda.txt        Tabela x, T_d, T e Q de cada lambda (colunas)
    ├── J_caso_base.png                J e norma do gradiente por iteração, caso base
    ├── historico_J.png                J e norma do gradiente por iteração, cada lambda
    ├── perfis_temperatura.png         T_i obtidas e T_d ao longo da barra
    ├── potencias.png                  Q_i em função de x_i
    └── acoplamento_entre_volumes.png  Resposta da barra a um só aquecedor
```

## 5. Dicionário de variáveis

### `problema_barra.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `comprimento_barra` | $`L`$ | m | float |
| `condutividade_termica` | $`k`$ | W/(m·K) | float |
| `area_secao` | $`A_c`$ | m² | float |
| `perimetro_secao` | $`P`$ | m | float |
| `coeficiente_conveccao` | $`h`$ | W/(m²·K) | float |
| `temperatura_ambiente` | $`T_\infty`$ | °C | float |
| `numero_de_volumes` | $`N`$ | - | int |
| `escala_temperatura`, `escala_potencia` | $`\Delta T_{ref}`$ e $`Q_{ref}`$ | K, W | float |
| `peso_base` | $`\lambda`$ do caso base | - | float |
| `pesos_investigados` | $`\lambda`$ do item 11 | - | list de float |
| `amplitude_perfil_desejado`, `largura_relativa_perfil` | 60 K e 0,20 (fração de $`L`$) do perfil $`T_d`$ | K, - | float |
| `tolerancia_gradiente`, `max_iteracoes` | critérios de parada | -, - | float, int |
| `n_volumes` (argumento) | $`N`$ recebido pelas funções | - | int |
| `largura_volume` | $`\Delta x = L/N`$ | m | float |
| `condutancia_entre_volumes` | $`G = kA_c/\Delta x`$ | W/K | float |
| `condutancia_convectiva` | $`C = hP\Delta x`$ | W/K | float |
| `posicoes` / `posicoes_dos_centros` | $`x_i = (i - 1/2)\Delta x`$ | m | list de float |
| `largura` (em `perfil_desejado`) | $`0{,}20\,L`$ | m | float |
| `temperatura_desejada` | $`T_{d,i}`$ | °C | list de float |

### `operacoes_vetoriais.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `u`, `v` | vetores de mesmo tamanho | - | list de float |

### `algoritmo_thomas.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `e`, `f`, `g` | diagonais inferior, principal e superior de $`A`$ (`e[0]` e `g[n-1]` não são usados) | W/K | list de float |
| `e_lu`, `f_lu` | fatores de $`[L]`$ e diagonal de $`[U]`$ | - | list de float |
| `r` | termos independentes | - | list de float |
| `n`, `k` | ordem do sistema e índice de linha | - | int |
| `d` | vetor intermediário da substituição progressiva | - | list de float |
| `x` | solução do sistema | - | list de float |

### `modelo_termico.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `condutancia_g`, `condutancia_c` (argumentos de `montar_matriz`) | $`G`$ e $`C`$ | W/K | float |
| `e`, `f`, `g` | diagonais de $`A`$ | W/K | list de float |
| `sistema` | tupla `(e_lu, f_lu, g)` com $`A`$ já fatorada | - | tupla |
| `lado_direito` | vetor do lado direito do sistema a resolver | - | list de float |
| `potencias` | $`Q`$ | W | list de float |
| `peso_lambda` | $`\lambda`$ | - | float |
| `temperaturas` | $`T`$ | °C | list de float |
| `residuos` | $`r = T - T_d`$ | K | list de float |
| `termo_termico`, `termo_potencia` | $`r^T r/(2\Delta T_{ref}^2)`$ e $`\lambda Q^T Q/(2Q_{ref}^2)`$ | - | float |
| `j` | $`J(Q)`$ | - | float |
| `p` | vetor auxiliar, solução de $`A p = r/\Delta T_{ref}^2`$ | 1/W | list de float |
| `gradiente` | $`g = \nabla J(Q)`$ | 1/W | list de float |

### `gradiente_descendente.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `potencias` | $`Q^{(m)}`$, vetor de potências da iteração atual | W | list de float |
| `historico_j` | $`J`$ em cada iteração (a primeira entrada é a iteração 0) | - | list de float |
| `historico_norma_gradiente` | $`\lVert g \rVert_2`$ em cada iteração | 1/W | list de float |
| `convergiu` | indica se a norma do gradiente ficou abaixo da tolerância | - | bool |
| `iteracao` | contador $`m`$ | - | int |
| `temperaturas`, `j`, `gradiente` | $`T`$, $`J`$ e $`g`$ da iteração | °C, -, 1/W | list, float, list |
| `norma_gradiente` | $`\lVert g \rVert_2`$ | 1/W | float |
| `z` | solução de $`A z = g`$ | - | list de float |
| `gg`, `zz` | $`g^T g`$ e $`z^T z`$ | - | float |
| `passo_otimo` | $`\alpha`$, passo que minimiza $`J`$ ao longo de $`-g`$ | W² | float |
| `erro_termico` | $`E_T = \sqrt{\tfrac1N\sum(T_i - T_{d,i})^2}`$ | K | float |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `tolerancia_teste_q_zero` | erro máximo aceito no teste com $`Q = 0`$ | K | float |
| `potencia_do_teste_gradiente` | $`Q_i`$ usado na verificação do gradiente (0,5) | W | float |
| `epsilon_diferencas_finitas` | $`\varepsilon`$ das diferenças finitas centrais ($`10^{-5}`$) | W | float |
| `componentes_exibidas` | índices mostrados (primeira, do meio e última) | - | list de int |
| `passo_derivada_direcional`, `passo_teste_de_descida` | passos do teste de direção de descida | - | float |
| `volume_aquecido_no_acoplamento` | índice do único aquecedor ligado no teste de acoplamento (o 10º) | - | int |
| `volumes_exibidos_no_acoplamento` | índices mostrados na tabela de acoplamento | - | list de int |
| `numero_de_perturbacoes`, `amplitude_das_perturbacoes`, `semente_das_perturbacoes` | teste de otimalidade: 1000 perturbações de até 0,05 W, com semente fixa | -, W, - | int, float, int |
| `sistema` | tupla da matriz fatorada | - | tupla |
| `resultados` | lista com um dicionário por $`\lambda`$ | - | list de dict |
| `aquecimento` | $`T - T_\infty`$ com só um aquecedor ligado (coluna de $`A^{-1}`$) | K | list de float |
| `parametro_da_aleta` | $`m = \sqrt{hP/(kA_c)}`$ | 1/m | float |
| `relatorio` | linhas de texto do relatório | - | list de str |

### `graficos.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `CORES` | uma cor por valor de $`\lambda`$, na mesma ordem em todas as figuras | - | list de str |
| `ESPESSURA_LINHA` | espessura das linhas dos gráficos | pt | float |

## 6. Dependências e bibliotecas

- `main.py`, `problema_barra.py`, `modelo_termico.py`, `gradiente_descendente.py`, `algoritmo_thomas.py` e `operacoes_vetoriais.py`: apenas a biblioteca padrão do Python 3 (`math`, `os` e `random`). O sistema linear é resolvido pelo algoritmo de Thomas escrito aqui e a otimização é o aclive máximo implementado aqui; nenhuma função pronta de solução de sistemas ou de otimização é usada. Os vetores são listas Python, e o `numpy` não é necessário.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados do problema ficam no início de `problema_barra.py`; as configurações das verificações (passos, número de perturbações, semente) ficam no início de `main.py`.

**Saídas:**
- Console: dados e grandezas da malha; teste com $`Q = 0`$; verificação do gradiente; direção de descida; acoplamento entre volumes; caso base (com $`Q^*`$ e $`T`$ de cada volume); tabelas de convergência e de temperatura e potências para os três $`\lambda`$; teste de otimalidade.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/solucoes_por_lambda.txt`: $`x_i`$, $`T_{d,i}`$ e, para cada $`\lambda`$, $`T_i`$ e $`Q_i`$.
- `outputs/*.png`: figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `PPC_04_Aclive_Maximo_Barra`:

```bash
python main.py       # testes, otimização para os três lambdas e relatório em outputs/
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python PPC_04_Aclive_Maximo_Barra/main.py`); as saídas são sempre salvas na pasta `outputs/` do PPC4. A execução leva menos de um segundo. O código roda os três casos de $`\lambda`$ em sequência, sem ajuste manual entre eles.

## 9. Resultados

**Caso base ($`\lambda = 0{,}02`$)**: convergência em **133 iterações**.

| Grandeza | Valor |
|---|---|
| $`J(Q^{(0)})`$, com $`Q^{(0)} = 0`$ | 2,50662717 |
| $`J(Q^*)`$ | 0,22003247 |
| $`\lVert\nabla J(Q^*)\rVert_2`$ | $`9{,}93 \times 10^{-7}`$ (menor que $`10^{-6}`$) |
| Iterações | 133 |

Potências ótimas $`Q^*`$ (W). O perfil é simétrico em relação ao centro da barra ($`Q_i = Q_{21-i}`$), então a tabela mostra a metade esquerda:

| $`i`$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $`x_i`$ (m) | 0,0075 | 0,0225 | 0,0375 | 0,0525 | 0,0675 | 0,0825 | 0,0975 | 0,1125 | 0,1275 | 0,1425 |
| $`Q_i^*`$ (W) | −0,4132 | −0,4541 | −0,5049 | −0,5052 | −0,3819 | −0,0777 | +0,4108 | +1,0061 | +1,5563 | +1,8890 |

A lista completa de $`Q^*`$, $`T_i`$ e $`T_{d,i}`$ está em [`outputs/resultados.txt`](outputs/resultados.txt).

![Função objetivo e norma do gradiente no caso base](outputs/J_caso_base.png)

**Investigação do peso $`\lambda`$ (item 11):**

| $`\lambda`$ | Iterações | $`J(Q^*)`$ | $`E_T`$ (K) | $`\lVert Q^*\rVert_2`$ (W) | $`\min Q_i`$ (W) | $`T_{max}`$ (°C) | $`\kappa(H)`$ |
|---|---|---|---|---|---|---|---|
| 0,001 | 1203 | 0,016221 | 0,4737 | 5,5852 | −0,8910 | 83,04 | 1670,5 |
| 0,02 | 133 | 0,220032 | 4,4830 | 4,0522 | −0,5052 | 74,45 | 96,7 |
| 0,2 | 27 | 0,892437 | 13,4483 | 1,9750 | −0,2158 | 56,48 | 10,6 |

O perfil desejado tem máximo de 84,07 °C no centro.

![Perfis de temperatura](outputs/perfis_temperatura.png)

![Potências ótimas](outputs/potencias.png)

![Histórico da função objetivo e do gradiente](outputs/historico_J.png)

## 10. Questões do enunciado

**Teste obrigatório: com $`Q = 0`$, $`T_i = T_\infty`$. Por quê?**
A soma de cada linha de $`A`$ vale $`C`$: nas linhas internas, $`-G + (2G + C) - G = C`$, e nas extremidades, $`(G + C) - G = C`$. Logo $`A\,(T_\infty \mathbf{1}) = C\,T_\infty \mathbf{1}`$, que é o sistema com $`Q = 0`$, e a solução é única porque $`A`$ é definida positiva. Fisicamente, sem fonte e com as pontas isoladas, a única troca de calor é a convecção com o ar, e o equilíbrio é a temperatura ambiente. O programa obtém $`\max\lvert T_i - T_\infty\rvert = 7{,}1 \times 10^{-15}`$ K.

**Verificação do gradiente (item 7).** Com $`Q_i = 0{,}5`$ W, $`\lambda = 0{,}02`$ e $`\varepsilon = 10^{-5}`$ W, o gradiente analítico e as diferenças finitas centrais coincidem:

| Componente | Diferenças finitas | Analítico | Erro relativo |
|---|---|---|---|
| 1 | 0,64307861547 | 0,64307861552 | $`7{,}5 \times 10^{-11}`$ |
| 10 | 0,28834048404 | 0,28834048401 | $`1{,}3 \times 10^{-10}`$ |
| 20 | 0,64307861551 | 0,64307861552 | $`5{,}6 \times 10^{-12}`$ |

O maior erro relativo entre as 20 componentes é $`2{,}2 \times 10^{-10}`$.

**12.1) Por que a temperatura de um volume depende também das potências dos vizinhos?**
Porque o calor se conduz ao longo da barra: a equação de cada volume contém $`-G\,T_{i\pm1}`$, então a temperatura $`T_i`$ depende de $`T_{i\pm1}`$, que dependem de seus vizinhos, e assim por diante. Formalmente, $`T = A^{-1}(Q + C T_\infty\mathbf{1})`$, e $`A^{-1}`$ é uma matriz **cheia** (sem zeros), cuja coluna $`j`$ diz como todas as temperaturas respondem ao aquecedor $`j`$. O programa liga só o aquecedor 10 (1 W) e mostra a resposta:

| Volume | 1 | 5 | 10 (aquecido) | 15 | 20 |
|---|---|---|---|---|---|
| $`T_i - T_\infty`$ (K) | 2,66 | 3,68 | 8,24 | 3,53 | 2,22 |
| Relativo ao volume aquecido | 0,32 | 0,45 | 1,00 | 0,43 | 0,27 |

O volume 1, a nove volumes de distância, ainda sobe um terço do que sobe o aquecido. O alcance do acoplamento é o comprimento de decaimento $`1/m = \sqrt{kA_c/(hP)} = 7{,}9`$ cm, cerca de 5 volumes, grande porque $`G/C = 27{,}8`$: o calor percorre bastante da barra antes de ser perdido por convecção. Por isso otimizar cada aquecedor isoladamente não funciona, e as 20 potências precisam ser escolhidas em conjunto.

![Resposta a um só aquecedor](outputs/acoplamento_entre_volumes.png)

**12.2) Por que $`\Delta T_{ref}`$ e $`Q_{ref}`$? O que significa aumentar $`\lambda`$?**
O erro térmico está em kelvins e a potência em watts, e somar o quadrado de grandezas com unidades diferentes faria o peso relativo depender das unidades escolhidas (trocar W por kW mudaria o problema). Dividindo cada grandeza por uma escala de mesma unidade, os dois termos de $`J`$ ficam adimensionais: um erro de 6 K vale $`6/60 = 0{,}1`$ e uma potência de 0,5 W vale $`0{,}5/1 = 0{,}5`$. As escalas não são incógnitas; apenas definem a "régua". Aumentar $`\lambda`$ aumenta a importância relativa da penalização de potência: o otimizador aceita mais erro de temperatura para gastar menos potência.

**12.3) Por que $`-\nabla J`$ é direção de descida quando $`\nabla J \ne 0`$?**
A derivada de $`J`$ ao longo de uma direção $`d`$ é $`\nabla J \cdot d`$; com $`d = -g`$ ela vale $`-\lVert g\rVert^2 < 0`$. Pela expansão de Taylor, $`J(Q - \alpha g) = J(Q) - \alpha\lVert g\rVert^2 + O(\alpha^2)`$, que é menor que $`J(Q)`$ para $`\alpha > 0`$ suficientemente pequeno. No caso quadrático isso é exato: $`\varphi(\alpha) = J - \alpha\,g^T g + \tfrac12\alpha^2\,g^T H g`$, e como $`H`$ é definida positiva, $`\varphi`$ tem mínimo em $`\alpha = g^T g/(g^T H g) > 0`$. Conferência numérica ($`Q_i = 0{,}5`$ W): a derivada por diferenças finitas em $`\alpha`$ vale $`-4{,}974826`$, igual a $`-g^T g`$, e $`J`$ cai de 2,45754 para 2,45257 com $`\alpha = 10^{-3}`$.

**12.4) Como a regularização afeta o erro térmico e a intensidade das potências?**
Aumentar $`\lambda`$ aumenta o erro térmico e reduz as potências, como mostra a tabela da seção 9: ao passar de $`\lambda = 0{,}001`$ para 0,2, $`E_T`$ vai de 0,47 K para 13,45 K e $`\lVert Q\rVert_2`$ cai de 5,59 W para 1,97 W. A temperatura máxima obtida cai de 83,0 °C (quase o 84,1 °C desejado) para 56,5 °C, e o perfil fica mais largo e achatado, com as pontas mais quentes que o desejado (33,2 °C contra 25,2 °C no volume 1 para $`\lambda = 0{,}2`$). A decomposição de $`J`$ mostra a troca: $`J_T = r^T r/(2\Delta T_{ref}^2)`$ passa de 0,0006 para 0,0558 e 0,5024, enquanto $`J_Q`$ passa de 0,0156 para 0,1642 e 0,3901 (a $`J_Q`$ de $`\lambda = 0{,}001`$ é pequena porque o próprio $`\lambda`$ é pequeno). A regularização também **acelera a convergência**: 1203, 133 e 27 iterações, porque ela soma $`\lambda/Q_{ref}^2`$ a todos os autovalores de $`H`$ e reduz $`\kappa(H)`$ de 1670 para 97 e 10,6. Sem regularização ($`\lambda = 0`$) o problema continuaria bem posto, mas muito pior condicionado ($`\kappa = 12\,416`$). O gráfico da norma do gradiente mostra uma oscilação em zigue-zague entre iterações vizinhas, típica do aclive máximo quando $`\kappa`$ é grande.

**12.5) Alguma potência ótima foi negativa? Qual a interpretação física e que restrição seria necessária?**
Sim, em todos os casos: 14, 12 e 8 dos 20 aquecedores têm $`Q_i < 0`$ para $`\lambda = 0{,}001`$; $`0{,}02`$ e $`0{,}2`$, concentrados nas pontas da barra, com mínimos de −0,891; −0,505 e −0,216 W. Potência negativa é **resfriamento ativo** (extração de calor, como um elemento Peltier ou uma serpentina refrigerada), algo que uma resistência elétrica não faz. O mecanismo é o do item 12.1: os aquecedores centrais, fortes, espalham calor por condução até as pontas, onde o perfil desejado é quase o ambiente (25,2 a 29,3 °C); para o modelo manter a temperatura perto de $`T_d`$ ali, o otimizador "tira" calor das pontas. Na solução base, o volume 1 chega a 24,59 °C, abaixo do ambiente, o que só é possível com resfriamento. Em um sistema só com resistências, seria preciso impor $`Q_i \ge 0`$ para todo $`i`$ (restrições de desigualdade simples). O problema passa a ser de **programação quadrática** (função objetivo quadrática, restrições lineares), com $`N`$ restrições para $`N`$ incógnitas, e a solução não anula mais o gradiente: nos aquecedores desligados ($`Q_i = 0`$) valeria $`g_i \ge 0`$, e nos ligados $`g_i = 0`$. Métodos como gradiente projetado (projetar $`Q`$ em $`Q \ge 0`$ a cada passo) resolveriam o problema; o erro térmico nas pontas seria maior que o obtido aqui.

**12.6) Por que reutilizar Thomas é mais apropriado do que calcular $`A^{-1}`$ explicitamente?**
O que o gradiente e o passo ótimo precisam são produtos $`A^{-1}v`$ (para $`T`$, $`p`$ e $`z`$), e eles saem direto da solução de $`A x = v`$, sem formar a inversa. Thomas aproveita que $`A`$ é tridiagonal: a fatoração custa $`O(N)`$ operações e cada substituição também, e só três vetores precisam ser guardados. A inversa de uma matriz tridiagonal é **cheia** (a tabela do item 12.1 mostra que todos os volumes respondem a um único aquecedor): calculá-la custa da ordem de $`N^3`$ operações, guardá-la custa $`N^2`$ números, e cada produto $`A^{-1}v`$ custa $`N^2`$ operações. Para $`N = 20`$ a diferença é pequena em tempo absoluto, mas o custo cresce rápido: com $`N = 10^4`$ volumes, Thomas gasta da ordem de $`10^5`$ operações por sistema, contra $`10^8`$ do produto com a inversa e $`10^{12}`$ para formá-la. Além disso, a inversa explícita costuma ser menos precisa do que resolver o sistema diretamente. Neste programa, $`A`$ é fatorada **uma só vez** (`preparar_sistema`), e todas as iterações, dos três $`\lambda`$, reutilizam essa fatoração.

## 11. Validação metodológica

**a) Teste $`Q = 0`$.** $`\max\lvert T_i - T_\infty\rvert = 7{,}1 \times 10^{-15}`$ K.

**b) Gradiente.** Concordância de $`10^{-10}`$ (erro relativo) com diferenças finitas centrais nas 20 componentes (tabela na seção 10).

**c) Direção de descida.** A derivada numérica de $`J(Q - \alpha g)`$ em $`\alpha = 0`$ coincide com $`-g^T g`$ (seis dígitos).

**d) Otimalidade.** Em cada $`\lambda`$, 1000 perturbações aleatórias de até 0,05 W por componente em torno de $`Q^*`$ (semente fixa) **nunca diminuem** $`J`$ (0 de 1000 em cada caso). O menor aumento de $`J`$ foi $`3{,}5 \times 10^{-5}`$, $`1{,}7 \times 10^{-4}`$ e $`9{,}0 \times 10^{-4}`$ para $`\lambda = 0{,}001`$; $`0{,}02`$ e $`0{,}2`$.

**e) Comparação com a solução direta.** Conferi uma vez, **fora do repositório** e com `numpy.linalg`, que o minimizador exato é $`Q^* = -H^{-1}A^{-1}(T_\infty\mathbf{1} - T_d)/\Delta T_{ref}^2`$. A maior diferença entre esse $`Q^*`$ e o do aclive máximo é $`1{,}5 \times 10^{-4}`$ W ($`\lambda = 0{,}001`$), $`1{,}3 \times 10^{-5}`$ W ($`0{,}02`$) e $`8{,}6 \times 10^{-7}`$ W ($`0{,}2`$), compatível com o critério de parada ($`\lVert Q - Q^*\rVert \lesssim \lVert g\rVert/h_{min}`$). Os valores de $`J(Q^*)`$ coincidem até $`2 \times 10^{-10}`$.

**f) Simetria.** O problema é simétrico em torno do centro, e $`Q^*`$ também: $`\max\lvert Q_i - Q_{21-i}\rvert`$ é de $`10^{-15}`$ a $`10^{-8}`$ W.

**g) Condicionamento.** $`\kappa(H)`$ calculado pelos autovalores em forma fechada é 1670,5; 96,7 e 10,6, o que explica a ordem do número de iterações (1203, 133, 27). Os valores coincidem com os do cálculo numérico independente da nota (e).

**h) Variação do número de iterações.** A norma do gradiente oscila em zigue-zague a cada iteração, então o instante em que ela cruza $`10^{-6}`$ depende dos erros de arredondamento. Uma versão equivalente (Thomas refeito em cada resolução, com `numpy`) deu 135, 1199 e 27 iterações; esta versão (fatoração única) dá 133, 1203 e 27. $`Q^*`$, $`J(Q^*)`$ e $`E_T`$ coincidem nos dígitos mostrados em ambas.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Otimização multidimensional sem restrições: métodos de gradiente.)
- GONTIJO, Rafael Gabler. *Atividade e Programa para Casa #4*. Brasília: Universidade de Brasília, Departamento de Engenharia Mecânica, 9 nov. 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
- GONTIJO, Rafael Gabler. *Notas de aula do curso de Cálculo Numérico Aplicado*. Brasília: Universidade de Brasília, 2026.
