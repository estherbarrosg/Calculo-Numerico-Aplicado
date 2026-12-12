# Atividade Prática 03 - Método de Newton-Raphson para Sistemas Não Lineares

> Atividade prática proposta em aula para treinar o método de Newton-Raphson em sistemas de equações. Não é um PPC.

## 1. Resumo operacional

Uma tubulação transporta uma vazão total conhecida $`Q`$. Em um ponto $`A`$, o escoamento se divide em dois ramos paralelos, que voltam a se encontrar em um ponto $`B`$. O ramo 1 tem comprimento $`L_1`$ e diâmetro $`D_1`$. O ramo 2 tem comprimento $`L_2`$, diâmetro $`D_2`$ e uma válvula parcialmente aberta. O programa determina **quanto da vazão total passa por cada ramo**, isto é, as vazões $`Q_1`$ e $`Q_2`$.

Como os dois ramos ligam os mesmos pontos $`A`$ e $`B`$, duas condições valem ao mesmo tempo:

1. **conservação da vazão** na bifurcação;
2. **igualdade da perda de carga** entre $`A`$ e $`B`$ pelos dois caminhos.

Isso dá um sistema de duas equações não lineares com duas incógnitas, resolvido pelo método de Newton-Raphson para sistemas, com a regra de Cramer para o sistema linear 2x2 de cada iteração.

Dados do problema:

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Vazão total | $`Q`$ | 0,050 | m³/s |
| Gravidade | $`g`$ | 9,81 | m/s² |
| Comprimento do ramo 1 | $`L_1`$ | 30 | m |
| Diâmetro do ramo 1 | $`D_1`$ | 0,10 | m |
| Fator de atrito do ramo 1 | $`f_1`$ | 0,020 | - |
| Perda localizada do ramo 1 | $`K_1`$ | 1,5 | - |
| Comprimento do ramo 2 | $`L_2`$ | 20 | m |
| Diâmetro do ramo 2 | $`D_2`$ | 0,08 | m |
| Fator de atrito do ramo 2 | $`f_2`$ | 0,022 | - |
| Perda localizada do ramo 2 | $`K_2`$ | 1,0 | - |
| Perda localizada da válvula | $`K_v`$ | 8,0 | - |

## 2. Fundamentação matemática

**Perdas de carga.** A perda distribuída é dada por Darcy-Weisbach, $`h_f = f\,\dfrac{L}{D}\,\dfrac{U^2}{2g}`$, e as localizadas por $`h_m = K\,\dfrac{U^2}{2g}`$. Em uma tubulação circular, $`U = \dfrac{4Q}{\pi D^2}`$. Substituindo, a perda total de cada ramo fica proporcional ao quadrado da vazão:

```math
h_{L,1} = R_1 Q_1^2, \qquad h_{L,2} = R_2 Q_2^2
```

```math
R_1 = \left(f_1\frac{L_1}{D_1} + K_1\right)\frac{8}{g\pi^2 D_1^4}, \qquad R_2 = \left(f_2\frac{L_2}{D_2} + K_2 + K_v\right)\frac{8}{g\pi^2 D_2^4}
```

Numericamente, $`R_1 = 6197{,}0143`$ s²/m⁵ e $`R_2 = 29250{,}2302`$ s²/m⁵.

**Sistema não linear.**

```math
F_1(Q_1, Q_2) = Q_1 + Q_2 - Q = 0 \qquad \text{(conservação da vazão)}
```

```math
F_2(Q_1, Q_2) = R_1 Q_1^2 - R_2 Q_2^2 = 0 \qquad \text{(igualdade das perdas de carga)}
```

**Matriz Jacobiana.** Derivadas parciais de $`F_1`$ e $`F_2`$ em relação a $`Q_1`$ e $`Q_2`$:

```math
J = \begin{pmatrix} \dfrac{\partial F_1}{\partial Q_1} & \dfrac{\partial F_1}{\partial Q_2} \\[2mm] \dfrac{\partial F_2}{\partial Q_1} & \dfrac{\partial F_2}{\partial Q_2} \end{pmatrix} = \begin{pmatrix} 1 & 1 \\ 2R_1Q_1 & -2R_2Q_2 \end{pmatrix}
```

**Linearização de Newton-Raphson.** Em torno da aproximação atual $`(Q_1^{(k)}, Q_2^{(k)})`$, as equações são trocadas por seus planos tangentes (série de Taylor de primeira ordem). As correções $`\Delta Q_1`$ e $`\Delta Q_2`$ vêm do sistema linear

```math
J^{(k)} \begin{pmatrix} \Delta Q_1 \\ \Delta Q_2 \end{pmatrix} = -\begin{pmatrix} F_1\big(Q_1^{(k)}, Q_2^{(k)}\big) \\ F_2\big(Q_1^{(k)}, Q_2^{(k)}\big) \end{pmatrix}, \qquad Q_i^{(k+1)} = Q_i^{(k)} + \Delta Q_i
```

**Regra de Cramer.** Para o sistema $`a\,\Delta Q_1 + b\,\Delta Q_2 = r_1`$ e $`c\,\Delta Q_1 + d\,\Delta Q_2 = r_2`$, com $`D = ad - bc`$:

```math
\Delta Q_1 = \frac{r_1 d - b r_2}{D}, \qquad \Delta Q_2 = \frac{a r_2 - r_1 c}{D}
```

**Solução em forma fechada (usada para validação).** Para vazões positivas, $`R_1Q_1^2 = R_2Q_2^2`$ dá $`Q_1 = \sqrt{R_2/R_1}\;Q_2`$. Junto com $`Q_1 + Q_2 = Q`$:

```math
Q_2 = \frac{Q}{1 + \sqrt{R_2/R_1}}, \qquad Q_1 = Q - Q_2
```

## 3. Algoritmo implementado

1. Estimativas iniciais: $`Q_1^{(0)} = 0{,}030`$ m³/s e $`Q_2^{(0)} = 0{,}020`$ m³/s. Elas já satisfazem a conservação da vazão, mas não a igualdade das perdas.
2. Em cada iteração $`k`$:
   1. avalia $`F_1`$ e $`F_2`$;
   2. calcula os quatro elementos da Jacobiana;
   3. monta o sistema $`J\,\Delta Q = -F`$;
   4. resolve o sistema 2x2 pela regra de Cramer;
   5. atualiza $`Q_1 \leftarrow Q_1 + \Delta Q_1`$ e $`Q_2 \leftarrow Q_2 + \Delta Q_2`$;
   6. testa o **critério de parada** $`\max(\lvert\Delta Q_1\rvert, \lvert\Delta Q_2\rvert) < 10^{-8}`$ m³/s (limite de 50 iterações).
3. Se o determinante de Cramer for zero (Jacobiana singular), o método para sem convergir.

**Leitura da tabela.** Em cada linha, $`Q_1`$, $`Q_2`$, $`F_1`$ e $`F_2`$ são os valores no **início** da iteração, e $`\Delta Q_1`$, $`\Delta Q_2`$ são as correções calculadas a partir deles.

![Soluções no plano das vazões](outputs/plano_vazoes.png)

A figura mostra cada equação como uma curva no plano $`(Q_1, Q_2)`$: $`F_1 = 0`$ é uma reta, e $`F_2 = 0`$ são duas retas pela origem ($`Q_2 = \pm Q_1\sqrt{R_1/R_2}`$, porque o sistema usa $`Q^2`$). O sistema tem, portanto, **duas soluções matemáticas**, mas só uma tem sentido físico.

## 4. Organização da pasta

```
03_Newton_Sistemas_Tubulacoes/
├── README.md              Este arquivo
├── main.py                Script principal: roda o método, verifica, valida, testa outras estimativas
├── problema_tubulacoes.py Dados, resistências R1 e R2, funções F1 e F2, Jacobiana e solução analítica
├── metodos_sistemas.py    Regra de Cramer 2x2 e Newton-Raphson para sistemas 2x2 (genéricos)
├── graficos.py            Gera as figuras de outputs/ (usa matplotlib)
└── outputs/
    ├── resultados.txt              Relatório gerado pelo main.py
    ├── plano_vazoes.png            Figura: soluções no plano das vazões
    └── convergencia_sistema.png    Figura: convergência para várias estimativas iniciais
```

## 5. Dicionário de variáveis

### `problema_tubulacoes.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `vazao_total` | $`Q`$, vazão total | m³/s | float |
| `gravidade` | $`g`$, aceleração da gravidade | m/s² | float |
| `comprimento_ramo1`, `comprimento_ramo2` | $`L_1`$ e $`L_2`$ | m | float |
| `diametro_ramo1`, `diametro_ramo2` | $`D_1`$ e $`D_2`$ | m | float |
| `fator_atrito_ramo1`, `fator_atrito_ramo2` | $`f_1`$ e $`f_2`$, fatores de atrito de Darcy | - | float |
| `k_localizado_ramo1`, `k_localizado_ramo2` | $`K_1`$ e $`K_2`$ | - | float |
| `k_valvula_ramo2` | $`K_v`$, perda localizada da válvula | - | float |
| `resistencia_ramo1`, `resistencia_ramo2` | $`R_1`$ e $`R_2`$ | s²/m⁵ | float |
| `vazao_ramo1`, `vazao_ramo2` (argumentos) | $`Q_1`$ e $`Q_2`$ | m³/s | float |
| `razao_vazoes` | $`k = \sqrt{R_2/R_1} = Q_1/Q_2`$ (solução analítica) | - | float |
| `sinal` | +1 solução física, -1 solução sem sentido físico | - | int |

### `metodos_sistemas.py`

Os nomes são genéricos, pois as funções servem para qualquer sistema 2x2: `x1` e `x2` correspondem a $`Q_1`$ e $`Q_2`$.

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `funcoes` | função $`(x_1, x_2) \to (F_1, F_2)`$ com os resíduos | - | função |
| `jacobiana` | função $`(x_1, x_2) \to (a, b, c, d)`$ com a Jacobiana | - | função |
| `chute_x1`, `chute_x2` | estimativas iniciais | m³/s | float |
| `tolerancia` | tolerância do critério de parada, $`10^{-8}`$ | m³/s | float |
| `max_iteracoes` | número máximo de iterações | - | int |
| `x1`, `x2` | aproximação atual da solução | m³/s | float |
| `f1`, `f2` | resíduos $`F_1`$ e $`F_2`$ na aproximação atual | m³/s e m | float |
| `a`, `b`, `c`, `d` | elementos da Jacobiana $`[[a, b], [c, d]]`$ | - | float |
| `determinante` | $`D = ad - bc`$ | - | float |
| `correcoes`, `correcao_x1`, `correcao_x2` | correções $`\Delta Q_1`$ e $`\Delta Q_2`$ | m³/s | tupla / float |
| `iteracao` | contador $`k`$ | - | int |
| `historico` | uma tupla por iteração: (k, $`Q_1`$, $`Q_2`$, $`F_1`$, $`F_2`$, $`\Delta Q_1`$, $`\Delta Q_2`$) | - | list de tuplas |
| `convergiu` | indica se o critério de parada foi atendido | - | bool |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `chute_inicial_ramo1`, `chute_inicial_ramo2` | $`Q_1^{(0)}`$ e $`Q_2^{(0)}`$ | m³/s | float |
| `tolerancia` | tolerância do critério de parada | m³/s | float |
| `max_iteracoes` | número máximo de iterações | - | int |
| `chutes_alternativos` | outras estimativas iniciais $`(Q_1, Q_2)`$ para a questão (f) | m³/s | list de tuplas |
| `vazao1`, `vazao2` | vazões convergidas | m³/s | float |
| `velocidade1`, `velocidade2` | $`U_1`$ e $`U_2`$ | m/s | float |
| `perda1`, `perda2` | $`h_{L,1}`$ e $`h_{L,2}`$ | m | float |
| `vazao1_analitica`, `vazao2_analitica` | solução em forma fechada | m³/s | float |
| `maior_diferenca` | maior diferença entre solução numérica e analítica | m³/s | float |
| `relatorio` | linhas de texto do relatório | - | list de str |

## 6. Dependências e bibliotecas

- `main.py`, `problema_tubulacoes.py` e `metodos_sistemas.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). **Não usa `numpy`**: o sistema linear 2x2 é resolvido pela regra de Cramer, escrita no próprio código, como pede o enunciado e o Manual de Boas Práticas (que proíbe resolvedores prontos de sistemas lineares).
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados do problema ficam no início de `problema_tubulacoes.py`; a configuração do método (estimativa inicial, tolerância, máximo de iterações e estimativas alternativas) fica no início de `main.py`.

**Saídas:**
- Console: $`R_1`$ e $`R_2`$; tabela de iterações com $`k`$, $`Q_1`$, $`Q_2`$, $`F_1`$, $`F_2`$, $`\Delta Q_1`$ e $`\Delta Q_2`$; vazões convergidas, número de iterações e velocidades; verificação física; validação analítica; tabela com outras estimativas iniciais.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/plano_vazoes.png` e `outputs/convergencia_sistema.png`: figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `03_Newton_Sistemas_Tubulacoes`:

```bash
python main.py       # resolve o problema e gera outputs/resultados.txt
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python Atividades_Praticas/03_Newton_Sistemas_Tubulacoes/main.py`); as saídas são sempre salvas na pasta `outputs/` desta atividade.

## 9. Resultados

Relatório completo, com a tabela de iterações, em [`outputs/resultados.txt`](outputs/resultados.txt).

| Grandeza | Ramo 1 | Ramo 2 |
|---|---|---|
| Coeficiente de resistência $`R`$ (s²/m⁵) | 6197,0143 | 29250,2302 |
| Vazão $`Q`$ (m³/s) | 0,034240 | 0,015760 |
| Velocidade média $`U`$ (m/s) | 4,3596 | 3,1354 |
| Perda de carga $`h_L`$ (m) | 7,265197 | 7,265197 |

O método convergiu em **4 iterações**, partindo de $`Q_1^{(0)} = 0{,}030`$ e $`Q_2^{(0)} = 0{,}020`$ m³/s.

![Convergência para várias estimativas iniciais](outputs/convergencia_sistema.png)

## 10. Questões para discussão

Respostas às questões do enunciado, com base nos resultados acima.

**a) Qual ramo transporta a maior parcela da vazão total? Relacione com $`R_1`$ e $`R_2`$.**
O ramo 1, com $`Q_1 = 0{,}034240`$ m³/s (68,5% da vazão total), contra $`Q_2 = 0{,}015760`$ m³/s. Como $`h_{L,1} = h_{L,2}`$, vale $`R_1 Q_1^2 = R_2 Q_2^2`$, ou seja, $`Q_1/Q_2 = \sqrt{R_2/R_1}`$. O ramo 2 tem diâmetro menor (0,08 m contra 0,10 m) e uma válvula com $`K_v = 8`$, então $`R_2 = 29250`$ é cerca de 4,7 vezes maior que $`R_1 = 6197`$. Para manter a mesma perda de carga, a vazão no ramo de maior resistência tem de ser menor: $`Q_1/Q_2 = \sqrt{29250/6197} \approx 2{,}17`$.

**b) Qual foi o número de iterações necessárias?**
4 iterações, com o critério $`\max(\lvert\Delta Q_1\rvert, \lvert\Delta Q_2\rvert) < 10^{-8}`$ m³/s.

**c) Os valores finais satisfazem a conservação da vazão e a igualdade das perdas de carga?**
Sim, os dois. $`Q_1 + Q_2 = 0{,}050000`$ m³/s, igual à vazão total $`Q`$, e $`h_{L,1} = h_{L,2} = 7{,}265197`$ m. A conservação da vazão é satisfeita já na estimativa inicial, e $`F_1`$ permanece em zero (até arredondamento) em todas as iterações, porque $`F_1`$ é linear. Só $`F_2`$ muda: cai de $`-6{,}12`$ m para $`-3{,}5 \times 10^{-8}`$ m.

**d) Por que o Newton-Raphson transforma, a cada iteração, o sistema não linear em um sistema linear?**
Porque resolver diretamente um sistema não linear em geral não é possível. O método substitui cada equação pelo seu plano tangente (série de Taylor de primeira ordem) na aproximação atual. O resultado é o sistema linear $`J\,\Delta Q = -F`$, que se resolve com ferramentas de álgebra linear (aqui, a regra de Cramer). A solução desse sistema leva à próxima aproximação, e o processo se repete.

**e) Qual é o papel da matriz Jacobiana?**
A Jacobiana reúne as derivadas parciais de todas as funções em relação a todas as variáveis. Ela é a generalização da derivada $`f'(x)`$ do Newton-Raphson de uma variável: define a inclinação do plano tangente que substitui as funções não lineares naquele ponto e, por isso, determina a direção e o tamanho das correções $`\Delta Q_1`$ e $`\Delta Q_2`$. Se ela é singular (determinante zero), as correções não podem ser calculadas.

**f) Repetindo com estimativas iniciais diferentes, o método converge para a mesma solução? O número de iterações muda?**
Depende de a estimativa inicial ter vazões positivas ou não. A tabela abaixo reúne a estimativa do enunciado (primeira linha) e as estimativas alternativas de `outputs/resultados.txt`:

| $`Q_1`$ inicial | $`Q_2`$ inicial | Iterações | $`Q_1`$ final | $`Q_2`$ final | Solução física? |
|---|---|---|---|---|---|
| 0,030 | 0,020 | 4 | 0,034240 | 0,015760 | sim |
| 0,040 | 0,010 | 4 | 0,034240 | 0,015760 | sim |
| 0,010 | 0,040 | 5 | 0,034240 | 0,015760 | sim |
| 0,025 | 0,025 | 4 | 0,034240 | 0,015760 | sim |
| 0,200 | 0,100 | 5 | 0,034240 | 0,015760 | sim |
| 0,010 | -0,020 | 9 | 0,092641 | -0,042641 | não (vazão negativa) |

Com estimativas de vazões positivas, o método chega sempre à mesma solução física, e o número de iterações muda um pouco (4 ou 5). Com $`Q_2`$ inicial negativo, o método converge para **outra** solução do sistema, $`Q_1 = 0{,}092641`$ e $`Q_2 = -0{,}042641`$ m³/s. Ela satisfaz as duas equações, mas não faz sentido físico: o ramo 2 teria escoamento invertido. Isso acontece porque o modelo $`h_L = R\,Q^2`$ não distingue o sentido do escoamento (o quadrado apaga o sinal) e, por isso, o sistema tem duas soluções matemáticas, ambas visíveis em `outputs/plano_vazoes.png`. Conclusão: a solução do problema é única apenas se for exigido $`Q_1, Q_2 > 0`$, e a estimativa inicial deve respeitar isso.

## 11. Validação metodológica

**a) Solução analítica em forma fechada.** Como $`R_1 Q_1^2 = R_2 Q_2^2`$ com vazões positivas dá $`Q_1/Q_2 = \sqrt{R_2/R_1}`$, o sistema tem solução exata: $`Q_2 = Q/(1 + \sqrt{R_2/R_1}) = 0{,}015760`$ m³/s e $`Q_1 = 0{,}034240`$ m³/s. A solução numérica coincide com a analítica: a maior diferença impressa em `outputs/resultados.txt` é 0,00e+00 m³/s, isto é, os dois resultados são iguais até o erro de arredondamento.

**b) Verificação física.** Para as vazões encontradas, $`Q_1 + Q_2 = 0{,}050000`$ m³/s (igual a $`Q`$) e $`h_{L,1} = h_{L,2} = 7{,}265197`$ m. As velocidades, $`U_1 = 4{,}36`$ m/s e $`U_2 = 3{,}14`$ m/s, são plausíveis para tubulações de água.

**c) Convergência quadrática.** A maior correção cai de $`4{,}0 \times 10^{-3}`$ para $`2{,}7 \times 10^{-4}`$, depois $`1{,}2 \times 10^{-6}`$ e $`2{,}6 \times 10^{-11}`$ m³/s. Cada correção é cerca de 17 vezes o quadrado da anterior (por exemplo, $`17 \cdot (2{,}7 \times 10^{-4})^2 \approx 1{,}2 \times 10^{-6}`$), que é o comportamento esperado de uma convergência quadrática.

**d) Concordância entre estimativas iniciais.** Cinco estimativas iniciais diferentes, com vazões positivas, levam à mesma solução, o que dá confiança de que o resultado não depende do ponto de partida.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulo sobre sistemas de equações não lineares: Newton-Raphson multidimensional.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Método de Newton-Raphson para Sistemas Não Lineares*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
