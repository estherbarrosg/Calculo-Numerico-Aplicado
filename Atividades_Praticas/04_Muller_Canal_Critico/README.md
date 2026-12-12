# Atividade Prática 04 - Método de Müller para a Profundidade Crítica em um Canal Trapezoidal

> Atividade prática proposta em aula para treinar o método de Müller. Não é um PPC.

## 1. Resumo operacional

Em um canal aberto de seção trapezoidal (largura de fundo $`b`$, inclinação lateral $`z : 1`$), o escoamento é **crítico** quando o número de Froude vale 1, isto é, quando os efeitos inerciais e gravitacionais se equilibram. A profundidade que satisfaz essa condição é a **profundidade crítica $`H_c`$**.

A condição de criticidade leva a um polinômio de sexta ordem em $`H`$, que não tem solução algébrica simples. O programa encontra $`H_c`$ pelo **método de Müller** para $`Q = 20`$ m³/s, confere fisicamente o resultado e, em seguida, repete o cálculo para vazões de 5 a 40 m³/s para construir o gráfico $`H_c \times Q`$.

Dados do problema:

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Largura de fundo | $`b`$ | 4,0 | m |
| Inclinação lateral | $`z`$ | 1,5 | - |
| Gravidade | $`g`$ | 9,81 | m/s² |
| Vazão do primeiro teste | $`Q`$ | 20 | m³/s |

## 2. Fundamentação matemática

O número de Froude é $`Fr = U/\sqrt{g D_h}`$, com $`U = Q/A`$ e $`D_h = A/T`$. A condição de escoamento crítico, $`Fr = 1`$, equivale a

```math
\frac{Q^2 T}{g A^3} = 1
```

Para a seção trapezoidal,

```math
A(H) = bH + zH^2 = H(b + zH), \qquad T(H) = b + 2zH
```

Substituindo, $`g\,(bH + zH^2)^3 - Q^2\,(b + 2zH) = 0`$. Expandindo o cubo, a profundidade crítica é raiz do polinômio de sexta ordem

```math
f(H) = g z^3 H^6 + 3 g b z^2 H^5 + 3 g b^2 z H^4 + g b^3 H^3 - 2 Q^2 z H - Q^2 b = 0
```

O coeficiente de $`H^2`$ é nulo. Como a expressão é de sexta ordem, ela pode ter até seis raízes, incluindo raízes negativas e complexas. Só uma raiz **real e positiva** tem sentido físico ($`H_c > 0`$). Pela regra de sinais de Descartes, os coeficientes de $`f`$ trocam de sinal uma única vez, então existe **exatamente uma raiz positiva**.

Para $`b = 4`$, $`z = 1{,}5`$ e $`Q = 20`$, o polinômio fica

```math
33{,}10875\,H^6 + 264{,}87\,H^5 + 706{,}32\,H^4 + 627{,}84\,H^3 - 1200\,H - 1600 = 0
```

> **Nota sobre o enunciado.** O item 2 do enunciado escreve o coeficiente de $`H^6`$ como $`2gz^3`$, mas a expansão de $`g(bH + zH^2)^3`$, a rotina do item 8 e o polinômio de verificação do próprio enunciado (33,10875 $`= g z^3`$) usam $`g z^3`$. O programa segue essa forma, e a validação abaixo confirma os coeficientes.

**Após a convergência**, a verificação física calcula $`A_c = bH_c + zH_c^2`$, $`T_c = b + 2zH_c`$ e $`Fr^2 = \dfrac{Q^2 T_c}{g A_c^3}`$, que deve valer 1.

![Polinômio f(H) e suas raízes reais](outputs/curva_polinomio.png)

## 3. Algoritmo implementado (método de Müller)

O método usa três aproximações $`H_0, H_1, H_2`$ para construir uma parábola que interpola $`f`$ nesses pontos. Uma das interseções da parábola com o eixo horizontal é a nova aproximação. Em cada iteração:

1. Calcula-se $`f_0 = f(H_0)`$, $`f_1 = f(H_1)`$ e $`f_2 = f(H_2)`$.
2. Passos e inclinações das secantes: $`h_0 = H_1 - H_0`$, $`h_1 = H_2 - H_1`$, $`\delta_0 = \dfrac{f_1 - f_0}{h_0}`$, $`\delta_1 = \dfrac{f_2 - f_1}{h_1}`$.
3. Coeficientes da parábola: $`a = \dfrac{\delta_1 - \delta_0}{h_1 + h_0}`$, $`b_M = a h_1 + \delta_1`$, $`c = f_2`$. O índice $`M`$ evita confusão com a largura $`b`$ do canal.
4. Discriminante $`D = \sqrt{b_M^2 - 4ac}`$ (pode ser complexo).
5. Denominador $`E = b_M + D`$ se $`\lvert b_M + D \rvert > \lvert b_M - D \rvert`$, senão $`E = b_M - D`$. Escolher o de maior módulo evita o cancelamento numérico.
6. Correção $`\Delta H = -\dfrac{2c}{E}`$ e nova aproximação $`H_3 = H_2 + \Delta H`$.
7. **Critério de parada:** $`\lvert H_3 - H_2 \rvert < 10^{-8}`$ m (limite de 50 iterações). Se não parou, faz-se $`H_0 \leftarrow H_1`$, $`H_1 \leftarrow H_2`$, $`H_2 \leftarrow H_3`$.

Como o discriminante pode ser negativo, o código usa números complexos (módulo `cmath`). Assim o método também consegue encontrar raízes complexas; a verificação de admissibilidade descarta as que não são reais e positivas.

A diferença para a secante é que a secante usa uma **reta** por dois pontos, e o Müller usa uma **parábola** por três.

## 4. Organização da pasta

```
04_Muller_Canal_Critico/
├── README.md                       Este arquivo
├── main.py                         Script principal: valida, resolve, testa chutes, varre vazões
├── problema_canal_trapezoidal.py   Geometria, polinômio, forma fatorada e Froude; sem método numérico
├── metodo_muller.py                Método de Müller (função genérica, serve para qualquer f(x))
├── graficos.py                     Gera as figuras de outputs/ (usa matplotlib)
└── outputs/
    ├── resultados.txt              Relatório gerado pelo main.py
    ├── hc_vs_q.txt                 Arquivo de duas colunas (Q e Hc), pedido no enunciado
    ├── curva_polinomio.png         Figura: f(H) e as raízes reais
    └── hc_vs_vazao.png             Figura: Hc em função de Q
```

## 5. Dicionário de variáveis

### `problema_canal_trapezoidal.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `largura_fundo_canal` | $`b`$, largura de fundo | m | float |
| `inclinacao_lateral_canal` | $`z`$, inclinação lateral ($`z : 1`$) | - | float |
| `aceleracao_gravidade` | $`g`$ | m/s² | float |
| `profundidade` | $`H`$, profundidade da água (pode ser complexa) | m | float ou complex |
| `vazao` | $`Q`$, vazão volumétrica | m³/s | float |
| `largura_fundo`, `inclinacao_lateral`, `gravidade` (argumentos) | $`b`$, $`z`$ e $`g`$ recebidos pelas funções | m, -, m/s² | float |
| `area`, `largura` | $`A(H)`$ e $`T(H)`$ | m² e m | float |
| `coeficiente` | coeficiente $`a_i`$ do polinômio, usado na regra de Horner | - | float |
| `resultado` | valor acumulado do polinômio $`f(H)`$ | - | float |

### `metodo_muller.py`

Os nomes são genéricos, pois a função serve para qualquer $`f(x)`$: aqui `x0`, `x1`, `x2` correspondem a $`H_0`$, $`H_1`$, $`H_2`$.

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `funcao` | função $`f`$ cuja raiz se procura | - | função |
| `x0`, `x1`, `x2` | três aproximações atuais | m | complex |
| `tolerancia` | tolerância do critério de parada, $`10^{-8}`$ | m | float |
| `max_iteracoes` | número máximo de iterações | - | int |
| `f0`, `f1`, `f2` | $`f`$ nos três pontos | - | complex |
| `passo0`, `passo1` | $`h_0`$ e $`h_1`$ | m | complex |
| `inclinacao0`, `inclinacao1` | $`\delta_0`$ e $`\delta_1`$, inclinações das secantes | - | complex |
| `a`, `b_muller`, `c` | coeficientes da parábola | - | complex |
| `discriminante` | $`D = \sqrt{b_M^2 - 4ac}`$ | - | complex |
| `denominador` | $`E`$, o de maior módulo entre $`b_M \pm D`$ | - | complex |
| `correcao` | $`\Delta H = -2c/E`$ | m | complex |
| `x3`, `f3` | nova aproximação e $`f(x_3)`$ | m e - | complex |
| `erro` | $`\lvert x_3 - x_2 \rvert`$, usado no critério de parada | m | float |
| `iteracao` | contador $`k`$ | - | int |
| `historico` | uma tupla por iteração: (k, $`x_0`$, $`x_1`$, $`x_2`$, $`x_3`$, $`f(x_3)`$, erro) | - | list de tuplas |
| `raiz` | última aproximação (parte imaginária ~0 indica raiz real) | m | complex |
| `convergiu` | indica se o critério de parada foi atendido | - | bool |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `vazao_teste` | $`Q`$ do primeiro teste | m³/s | float |
| `chute_inicial` | $`(H_0, H_1, H_2)`$ iniciais | m | tupla de float |
| `tolerancia` | tolerância do critério de parada | m | float |
| `max_iteracoes` | número máximo de iterações | - | int |
| `tolerancia_parte_imaginaria` | abaixo disso a raiz é considerada real | m | float |
| `chutes_alternativos` | outras aproximações iniciais, para a questão (f) | m | list de tuplas |
| `vazoes_varredura` | vazões da varredura (5 a 40) | m³/s | list de float |
| `coeficientes_enunciado` | coeficientes do polinômio de verificação do enunciado | - | tupla de float |
| `profundidades_conferencia` | profundidades para comparar forma expandida e fatorada | m | list de float |
| `profundidade_critica` | $`H_c`$ encontrada | m | float |
| `fr2` | $`Fr^2`$ na profundidade crítica | - | float |
| `varredura` | lista de (Q, Hc, iterações) | - | list de tuplas |
| `relatorio` | linhas de texto do relatório | - | list de str |

## 6. Dependências e bibliotecas

- `main.py`, `problema_canal_trapezoidal.py` e `metodo_muller.py`: apenas a biblioteca padrão do Python 3 (`os` e `cmath`). Nenhum pacote precisa ser instalado, e nenhuma função pronta de busca de raízes é usada.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados do canal ficam no início de `problema_canal_trapezoidal.py`; a configuração do método (vazão de teste, aproximações iniciais, tolerância, vazões da varredura) fica no início de `main.py`.

**Saídas:**
- Console: validação do polinômio; tabela de iterações; profundidade crítica, número de iterações, $`Fr^2`$ e admissibilidade; validação analítica; teste com outras aproximações iniciais; tabela da varredura de vazões.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/hc_vs_q.txt`: duas colunas, `Q` e `Hc`, uma linha por vazão.
- `outputs/curva_polinomio.png` e `outputs/hc_vs_vazao.png`: figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `04_Muller_Canal_Critico`:

```bash
python main.py       # resolve o problema e gera os arquivos de outputs/
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python Atividades_Praticas/04_Muller_Canal_Critico/main.py`); as saídas são sempre salvas na pasta `outputs/` desta atividade.

## 9. Resultados

Para $`Q = 20`$ m³/s, com $`H_0 = 0{,}5`$, $`H_1 = 1{,}0`$ e $`H_2 = 1{,}5`$ m, o método converge em **5 iterações** para

```math
H_c = 1{,}171045 \text{ m}, \qquad Fr^2 = 1{,}000000
```

Relatório completo, com a tabela de iterações, em [`outputs/resultados.txt`](outputs/resultados.txt).

Varredura de vazões ([`outputs/hc_vs_q.txt`](outputs/hc_vs_q.txt)):

| $`Q`$ (m³/s) | 5 | 10 | 15 | 20 | 25 | 30 | 35 | 40 |
|---|---|---|---|---|---|---|---|---|
| $`H_c`$ (m) | 0,507112 | 0,776569 | 0,989536 | 1,171045 | 1,331607 | 1,476888 | 1,610373 | 1,734394 |

![Profundidade crítica em função da vazão](outputs/hc_vs_vazao.png)

## 10. Questões para discussão

Respostas às questões do enunciado, com base nos resultados acima.

**a) Qual foi a profundidade crítica encontrada para $`Q = 20`$ m³/s?**
$`H_c = 1{,}171045`$ m, em 5 iterações.

**b) A solução satisfaz numericamente $`Fr \approx 1`$?**
Sim. Com $`A_c = bH_c + zH_c^2`$ e $`T_c = b + 2zH_c`$, o programa obtém $`Fr^2 = 1{,}000000`$ e, portanto, $`Fr = 1`$. Isso confirma que a raiz do polinômio corresponde ao escoamento crítico.

**c) Por que a equação resulta em um polinômio de sexta ordem?**
A área $`A(H) = bH + zH^2`$ é um polinômio de segunda ordem. A condição de criticidade contém $`A^3`$, e elevar um polinômio de grau 2 ao cubo dá grau 6. O lado $`Q^2 T`$ é de primeira ordem em $`H`$, então não altera o grau.

**d) Por que nem todas as raízes do polinômio são fisicamente possíveis?**
Um polinômio de sexta ordem pode ter até seis raízes, reais ou complexas, positivas ou negativas. Como $`H`$ é uma profundidade, só serve uma raiz real e positiva. Para $`Q = 20`$ m³/s, o programa encontrou, além de $`H_c = 1{,}1710`$ m, a raiz real negativa $`H = -1{,}4826`$ m e a raiz complexa $`H = -0{,}4279 - 1{,}4221\,i`$, ambas descartadas pela verificação de admissibilidade. A regra de Descartes garante que a raiz positiva é única.

**e) O que acontece com $`H_c`$ quando a vazão aumenta? O comportamento é coerente?**
$`H_c`$ cresce com $`Q`$ (de 0,507 m a 1,734 m ao passar de 5 para 40 m³/s), mas menos que proporcionalmente: a curva é côncava. É coerente: a condição crítica equivale a $`Q = \sqrt{g A^3 / T}`$, e esse valor cresce com $`H`$, então uma vazão maior exige uma profundidade maior para manter o equilíbrio entre inércia e gravidade.

**f) Repetindo para $`Q = 20`$ m³/s com três aproximações iniciais diferentes, o método converge para a mesma raiz?**
Nem sempre. Os resultados de `outputs/resultados.txt` mostram:

| $`H_0`$ | $`H_1`$ | $`H_2`$ | Iterações | Raiz encontrada | Admissível? |
|---|---|---|---|---|---|
| 0,5 | 1,0 | 1,5 | 5 | 1,171045 | sim |
| 1,0 | 2,0 | 3,0 | 9 | 1,171045 | sim |
| 0,5 | 1,5 | 2,5 | 8 | 1,171045 | sim |
| 0,1 | 0,3 | 0,6 | 7 | -1,482600 | não |
| 2,0 | 3,0 | 4,0 | 14 | -0,427935 - 1,422065 i | não |

Com pontos próximos da raiz positiva, o método converge sempre para $`H_c = 1{,}171045`$ m (variando o número de iterações). Com outros pontos iniciais, ele pode convergir para a raiz negativa ou para uma raiz complexa. O método de Müller converge para *alguma* raiz do polinômio, e a estimativa inicial decide qual; por isso a verificação de admissibilidade é indispensável.

**g) Qual é a função dos três pontos e a diferença para a reta da secante?**
Os três pontos definem uma parábola que interpola $`f`$ localmente, e a interseção dessa parábola com o eixo horizontal é a nova aproximação. A secante usa só dois pontos e uma reta. A parábola acompanha a curvatura da função, o que dá convergência mais rápida (ordem de cerca de 1,84, contra 1,62 da secante) e permite encontrar raízes complexas, porque uma parábola pode cruzar o eixo em valores complexos.

**h) Por que escolher o denominador de maior módulo é conveniente?**
A fórmula $`\Delta H = -2c/(b_M \pm D)`$ tem duas versões. Quando $`b_M`$ e $`D`$ são parecidos, uma delas subtrai números quase iguais, e o resultado sofre cancelamento numérico, com perda de dígitos. Escolher o sinal que **soma** os módulos (o de maior módulo) evita esse cancelamento e mantém o denominador longe de zero.

## 11. Validação metodológica

**a) Coeficientes do polinômio.** Os coeficientes calculados para $`Q = 20`$ m³/s coincidem com os do polinômio de verificação do enunciado, com diferença máxima de $`1{,}1 \times 10^{-13}`$.

**b) Expansão algébrica.** O polinômio expandido coincide com a forma $`g A^3 - Q^2 T`$ em $`H = 0{,}5`$ a $`2{,}0`$ m, com diferença máxima de $`3{,}6 \times 10^{-12}`$. Isso confirma a álgebra dos itens 1 e 2 do enunciado.

**c) Condição física.** Na raiz, $`f(H_c) = -2{,}3 \times 10^{-13}`$ e $`Fr^2 = 1{,}000000`$.

**d) Solução analítica de referência.** Para um canal **retangular** ($`z = 0`$), a criticidade dá $`H_c = \left(\dfrac{Q^2}{g b^2}\right)^{1/3}`$, o que para $`Q = 20`$ m³/s e $`b = 4`$ m resulta em $`1{,}36591498`$ m. O mesmo programa de Müller, com $`z = 0`$, encontra exatamente esse valor (diferença impressa: $`0{,}00 \times 10^{0}`$ m).

**e) Concordância entre aproximações iniciais.** Três conjuntos de pontos iniciais levam à mesma raiz admissível (tabela da questão f).

**f) Comportamento da curva.** $`H_c`$ cresce de forma monótona com $`Q`$, como previsto pela física (questão e).

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Capítulos sobre métodos abertos: Müller, e sobre raízes de polinômios.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade Prática de Programação: Método de Müller para Determinação da Profundidade Crítica em um Canal Trapezoidal*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
