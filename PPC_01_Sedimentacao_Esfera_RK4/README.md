# PPC1 - Sedimentação de uma Esfera em Baixo Reynolds com Runge-Kutta de 4ª Ordem

> Programa para Casa #1 (PPC1) de Cálculo Numérico Aplicado (ENM0227, UnB, 2026/2), prof. Rafael Gabler Gontijo. A Atividade para Casa correspondente (APC1, adimensionalização e planejamento do algoritmo) está em [`docs/APC1_Esther_Barros_Gomes.pdf`](docs/APC1_Esther_Barros_Gomes.pdf).

## 1. Resumo operacional

Uma pequena esfera de raio $`a`$ e massa específica $`\rho_s`$ cai a partir do repouso em um fluido de viscosidade $`\eta`$ e densidade $`\rho_f`$, sob gravidade. A velocidade da esfera cresce até uma **velocidade terminal**, quando o peso aparente (peso menos empuxo) se equilibra com o arrasto.

![Esquema da esfera em queda em um fluido viscoso](docs/esquema_esfera.png)

*Figura 1: esfera em queda a partir do repouso em um fluido viscoso. O arrasto de Stokes e a correção de Oseen se opõem ao peso aparente, e a velocidade cresce até a velocidade terminal (à direita, o comportamento qualitativo).*

O programa integra a equação de movimento, já **adimensionalizada**, com o **método de Runge-Kutta de quarta ordem (RK4)** escrito do zero, sem nenhuma biblioteca de integração. Ele faz as cinco análises pedidas no enunciado:

1. Compara o RK4 com a solução analítica de Stokes ($`Re \to 0`$) para vários números de Stokes;
2. Varia o passo de tempo $`h`$ para medir a ordem de convergência e achar o limite de estabilidade;
3. Resolve o caso com efeito inercial ($`Re_s \neq 0`$, correção de Oseen);
4. Valida a solução numérica com a solução analítica de Riccati;
5. Compara vários $`Re_s`$ com o limite $`Re \to 0`$ e discute o desvio.

Tudo é adimensional. Os dois parâmetros do problema são:

| Parâmetro | Símbolo | Significado | Valores estudados |
|---|---|---|---|
| Número de Stokes | $`St`$ | razão entre o tempo de relaxação da partícula e o tempo que a esfera, à velocidade de Stokes, leva para cair um raio | 0,05 a 5 |
| Reynolds de partícula | $`Re_s`$ | razão entre forças inerciais e viscosas do escoamento ao redor da esfera | 0 a 1 |

## 2. Fundamentação matemática

### 2.1 Equação de movimento e adimensionalização

Com arrasto de Stokes, correção de Oseen e peso aparente, o movimento vertical é (enunciado, eq. 14)

```math
m_p \frac{dv_z}{dt} = -6\pi\eta a\, v_z - \frac{9}{4}\pi\rho_f a^2 v_z^2 + \frac{4\pi a^3}{3}\Delta\rho\, g .
```

A velocidade de Stokes $`U_s`$ é aquela em que o arrasto linear equilibra o peso aparente: $`6\pi\eta a U_s = \frac{4}{3}\pi a^3 \Delta\rho\, g`$. Com $`v^*_z = v_z/U_s`$ e $`t^* = tU_s/a`$, dividindo todos os termos por $`6\pi\eta a U_s`$:

- o termo de inércia vira $`St\, dv^*_z/dt^*`$, com $`St = \dfrac{m_p U_s}{6\pi\eta a^2}`$;
- o termo de Stokes vira $`-v^*_z`$;
- o termo de Oseen vira $`-\frac{3}{8} Re_s\, {v^*_z}^2`$, com $`Re_s = \dfrac{\rho_f U_s a}{\eta}`$ (pois $`\frac{9}{4}/6 = \frac{3}{8}`$);
- o peso aparente vira exatamente $`1`$, por definição de $`U_s`$.

O resultado é a equação adimensional (enunciado, eq. 9), que depende só de $`St`$ e $`Re_s`$:

```math
St\,\frac{dv^*_z}{dt^*} = 1 - v^*_z - \frac{3}{8}\, Re_s\, {v^*_z}^2, \qquad v^*_z(0) = 0 .
```

A dedução completa está na APC1 ([`docs`](docs/APC1_Esther_Barros_Gomes.pdf)). A partir daqui, $`v`$ e $`t`$ denotam $`v^*_z`$ e $`t^*`$.

### 2.2 Soluções analíticas (usadas só para validar)

**Stokes ($`Re_s = 0`$).** A equação é linear, $`St\, v' = 1 - v`$, e a solução por fator integrante é

```math
v(t) = 1 - e^{-t/St} .
```

O tempo característico de relaxação é o próprio $`St`$: em $`t = St`$ a velocidade chega a $`1 - 1/e \approx 63{,}2\%`$ do valor terminal, e em $`t = St\ln 100 \approx 4{,}6\,St`$ chega a 99%.

**Oseen ($`Re_s \neq 0`$).** A equação é de Riccati com coeficientes constantes. A velocidade terminal ($`dv/dt = 0`$) é a raiz positiva de $`1 - v - \frac{3}{8}Re_s v^2 = 0`$:

```math
v_\infty = \frac{-1 + \sqrt{1 + \frac{3}{2}Re_s}}{\frac{3}{4}Re_s} = \frac{2}{1 + \sqrt{1 + \frac{3}{2}Re_s}} .
```

A segunda forma é algebricamente igual à primeira, mas não sofre cancelamento numérico para $`Re_s`$ pequeno e não divide por zero em $`Re_s = 0`$ (nela, $`v_\infty = 1`$). É a usada no código. A solução (enunciado, eqs. 10 e 11) é

```math
v(t) = v_\infty + \frac{1}{\dfrac{Q}{P} + \left(-\dfrac{1}{v_\infty} - \dfrac{Q}{P}\right)e^{-Pt}}, \qquad Q = \frac{3\,Re_s}{8\,St}, \quad P = -\frac{3\,Re_s\,v_\infty}{4\,St} - \frac{1}{St} .
```

O enunciado diz que não vai detalhar essa dedução, então ela foi refeita para conferir a fórmula. Com $`u = v - v_\infty`$, a EDO fica $`u' = Pu - Qu^2`$ (Bernoulli). Com $`w = 1/u`$ ela vira linear, $`w' = -Pw + Q`$, de solução $`w = Q/P + Ce^{-Pt}`$, e a condição inicial $`u(0) = -v_\infty`$ dá $`C = -1/v_\infty - Q/P`$. Além disso, como $`1 + \frac{3}{4}Re_s v_\infty = \sqrt{1 + \frac{3}{2}Re_s}`$, vale $`P = -\sqrt{1 + \frac{3}{2}Re_s}/St`$: o inverso de $`\lvert P \rvert`$ é o tempo de relaxação perto do equilíbrio, e ele **diminui** quando $`Re_s`$ aumenta. O programa também confere a fórmula numericamente (seção 11).

### 2.3 Método de Runge-Kutta de 4ª ordem

Para $`dy/dt = f(t, y)`$ com $`y(t_0) = y_0`$ e passo $`h`$:

```math
k_1 = f(t_i, y_i), \quad k_2 = f\!\left(t_i + \tfrac{h}{2},\, y_i + \tfrac{h}{2}k_1\right), \quad k_3 = f\!\left(t_i + \tfrac{h}{2},\, y_i + \tfrac{h}{2}k_2\right), \quad k_4 = f(t_i + h,\, y_i + hk_3)
```

```math
y_{i+1} = y_i + \frac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right) .
```

O erro local é $`O(h^5)`$ e o erro global é $`O(h^4)`$. Aqui $`y = v`$ e $`f(t, v) = \left(1 - v - \frac{3}{8}Re_s v^2\right)/St`$.

**Estabilidade.** Para a equação-teste $`y' = -\lambda y`$ (que é a de Stokes com $`\lambda = 1/St`$), o RK4 multiplica a solução a cada passo por $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$, com $`z = -h\lambda`$. O método só é estável se $`\lvert R(z) \rvert < 1`$, o que ocorre para $`h\lambda < 2{,}785`$. Logo, para $`St`$ pequeno é preciso $`h < 2{,}785\,St`$, mesmo que a solução já seja praticamente constante.

## 3. Algoritmo implementado

Este é o planejamento da APC1, na forma como foi implementado.

**Variáveis principais.** Parâmetros físicos $`St`$ e $`Re_s`$; variáveis do problema $`t`$ e $`v`$; parâmetros numéricos $`h`$, $`t_0 = 0`$, $`t_f`$ e os coeficientes $`k_1`$ a $`k_4`$.

**Entradas.** $`St`$, $`Re_s`$, $`h`$, $`t_f`$ e a condição inicial $`v(0) = 0`$ (repouso).

**Saídas.** Duas listas, uma com os instantes $`t_i`$ e outra com as velocidades $`v_i`$, que o `main.py` compara com a solução exata e usa nas tabelas e figuras.

**Armazenamento.** Duas listas Python (tempos e velocidades) por simulação; o `main.py` grava as velocidades em colunas em `outputs/dados_velocidade.txt`.

**Fluxo lógico.**

```
início
    definir St, Re_s, h, tf;  v <- 0;  t <- 0
    listas: tempos <- [0],  velocidades <- [0]
    n <- tf / h                          (número inteiro de passos)
    para i = 0, 1, ..., n-1:
        k1 <- f(t,       v)
        k2 <- f(t + h/2, v + h*k1/2)
        k3 <- f(t + h/2, v + h*k2/2)
        k4 <- f(t + h,   v + h*k3)
        v  <- v + h*(k1 + 2*k2 + 2*k3 + k4)/6
        t  <- (i + 1) * h                (e não t + h, para não acumular erro de arredondamento)
        guardar t e v nas listas
fim
```

O código separa três responsabilidades: o **problema** (`problema_esfera.py`, só equações), o **método** (`metodo_runge_kutta.py`, genérico, funciona para qualquer $`f(t, y)`$) e a **análise** (`main.py`).

## 4. Organização da pasta

```
PPC_01_Sedimentacao_Esfera_RK4/
├── README.md                  Este arquivo
├── main.py                    Script principal: as cinco análises do enunciado
├── problema_esfera.py         EDO adimensional e soluções analíticas (Stokes e Riccati)
├── metodo_runge_kutta.py      RK4 genérico (um passo e integração com passo fixo)
├── graficos.py                Gera as figuras de outputs/ (usa matplotlib)
├── docs/
│   ├── APC1_Esther_Barros_Gomes.pdf   APC1: adimensionalização e planejamento (PDF)
│   └── esquema_esfera.png             Esquema do problema (Figura 1 deste README)
└── outputs/
    ├── resultados.txt         Relatório completo gerado pelo main.py
    ├── dados_velocidade.txt   v*(t*) em colunas, para vários Re_s (St = 1)
    ├── comparacao_stokes.png  RK4 x Stokes para vários St
    ├── refinamento_passo.png  Erro x h e estabilidade
    ├── validacao_oseen.png    RK4 x Riccati e erro absoluto
    └── desvio_reynolds.png    Efeito de Re_s e desvio relativo a Stokes
```

## 5. Dicionário de variáveis

### `problema_esfera.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `COEFICIENTE_OSEEN` | fração $`3/8`$ do termo de Oseen na equação adimensional | - | float |
| `tempo` | $`t^*`$, tempo adimensional | - | float |
| `velocidade` | $`v^*`$, velocidade adimensional da esfera | - | float |
| `stokes` | $`St`$, número de Stokes | - | float |
| `reynolds` | $`Re_s`$, número de Reynolds de partícula | - | float |
| `arrasto_total` | $`v^* + \frac{3}{8}Re_s{v^*}^2`$, soma dos termos de arrasto | - | float |
| `velocidade_terminal` | $`v_\infty`$, velocidade em regime permanente | - | float |
| `q`, `p` | constantes $`Q`$ e $`P`$ da solução de Riccati | - | float |
| `razao_q_p` | $`Q/P`$ | - | float |
| `denominador` | denominador da fração de Riccati | - | float |

### `metodo_runge_kutta.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `funcao` | função $`f(t, y)`$ que devolve $`dy/dt`$ | - | função |
| `tempo`, `valor` | instante e solução atuais ($`t_i`$, $`y_i`$) | - | float |
| `passo` | $`h`$, tamanho do passo | - | float |
| `k1`, `k2`, `k3`, `k4` | inclinações do RK4 | - | float |
| `valor_inicial`, `tempo_inicial`, `tempo_final` | $`y_0`$, $`t_0`$ e $`t_f`$ | - | float |
| `numero_de_passos` | $`n = (t_f - t_0)/h`$, arredondado | - | int |
| `lista_tempos`, `lista_valores` | histórico da integração | - | list de float |
| `valor_atual`, `tempo_atual` | estado no passo em curso | - | float |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `velocidade_inicial` | $`v^*(0)`$, esfera em repouso | - | float |
| `tempo_final` | $`t^*`$ final dos estudos de comparação (20) | - | float |
| `passo_base` | $`h`$ das análises 1, 3, 4 e 5 (0,01) | - | float |
| `numeros_stokes` | valores de $`St`$ do item 1 | - | list de float |
| `stokes_refinamento`, `tempo_final_refinamento`, `passos_refinamento`, `reynolds_refinamento` | dados do estudo de convergência | - | float / list |
| `stokes_estabilidade`, `tempo_final_estabilidade`, `passos_estabilidade` | dados do estudo de estabilidade | - | float / list |
| `stokes_oseen`, `reynolds_oseen`, `stokes_varridos_oseen`, `tempos_amostra` | dados dos itens 3 e 4 | - | float / list |
| `reynolds_comparacao`, `instantes_desvio`, `fracao_terminal` | dados do item 5 | - | list / float |
| `epsilon_residuo` | passo da derivada por diferença central que confere a solução analítica | - | float |
| `relatorio` | linhas de texto do relatório | - | list de str |

O `graficos.py` só reaproveita essas variáveis do `main.py`; `CORES`, `ESPESSURA_LINHA` e `INTERVALO_MARCADORES` definem o estilo das figuras.

## 6. Dependências e bibliotecas

- `main.py`, `problema_esfera.py` e `metodo_runge_kutta.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). Nenhum pacote precisa ser instalado, e **nenhuma biblioteca de integração numérica é usada**, como exige o enunciado.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos.

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os parâmetros do estudo ficam no início de `main.py` (números de Stokes, Reynolds, passos, tempos finais).

**Saídas:**
- Console: o relatório completo das cinco análises.
- `outputs/resultados.txt`: o mesmo relatório.
- `outputs/dados_velocidade.txt`: $`v^*(t^*)`$ em colunas (um $`Re_s`$ por coluna), a cada 0,5 de $`t^*`$, com $`St = 1`$.
- `outputs/*.png`: quatro figuras geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `PPC_01_Sedimentacao_Esfera_RK4`:

```bash
python main.py       # roda as análises e grava resultados.txt e dados_velocidade.txt
python graficos.py   # gera as figuras em outputs/
```

Também funciona a partir da raiz do repositório (`python PPC_01_Sedimentacao_Esfera_RK4/main.py`); as saídas sempre vão para a pasta `outputs/` deste PPC. Tempo de execução: poucos segundos.

## 9. Resultados

### Item 1: $`Re \to 0`$, RK4 x Stokes ($`h = 0{,}01`$, $`t^* \in [0, 20]`$)

| $`St`$ | 0,05 | 0,1 | 0,5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|
| erro máx $`\lvert v_{RK4} - v_{exata}\rvert`$ | $`5{,}8\times10^{-6}`$ | $`3{,}3\times10^{-7}`$ | $`5{,}0\times10^{-10}`$ | $`3{,}1\times10^{-11}`$ | $`1{,}9\times10^{-12}`$ | $`4{,}9\times10^{-14}`$ |

Em $`t^* = St`$, todas as simulações dão $`v^* = 0{,}632121`$, que é $`1 - 1/e`$.

![RK4 x Stokes](outputs/comparacao_stokes.png)

### Item 2: efeito do passo $`h`$ ($`St = 1`$, $`t^* \in [0, 8]`$)

| $`h`$ | 1 | 0,5 | 0,25 | 0,125 | 0,0625 | 0,03125 | 0,015625 | 0,0078125 |
|---|---|---|---|---|---|---|---|---|
| erro máx (Stokes) | $`7{,}1\times10^{-3}`$ | $`2{,}9\times10^{-4}`$ | $`1{,}5\times10^{-5}`$ | $`8{,}3\times10^{-7}`$ | $`4{,}9\times10^{-8}`$ | $`3{,}0\times10^{-9}`$ | $`1{,}9\times10^{-10}`$ | $`1{,}2\times10^{-11}`$ |
| ordem observada | - | 4,61 | 4,30 | 4,15 | 4,08 | 4,04 | 4,02 | 4,01 |
| erro máx (Oseen, $`Re_s = 1`$) | $`2{,}7\times10^{-2}`$ | $`9{,}6\times10^{-4}`$ | $`4{,}5\times10^{-5}`$ | $`2{,}5\times10^{-6}`$ | $`1{,}5\times10^{-7}`$ | $`8{,}8\times10^{-9}`$ | $`5{,}4\times10^{-10}`$ | $`3{,}3\times10^{-11}`$ |
| ordem observada | - | 4,84 | 4,40 | 4,20 | 4,09 | 4,05 | 4,02 | 4,01 |

**Estabilidade** ($`St = 0{,}1`$, $`Re_s = 0`$, $`t^* \in [0, 3]`$):

| $`h`$ | $`h/St`$ | $`v^*(t_f)`$ RK4 | erro máx | situação |
|---|---|---|---|---|
| 0,05 | 0,5 | 1,000000 | $`2{,}9\times10^{-4}`$ | estável |
| 0,1 | 1,0 | 1,000000 | $`7{,}1\times10^{-3}`$ | estável |
| 0,2 | 2,0 | 0,999999 | $`2{,}0\times10^{-1}`$ | estável, mas impreciso no transiente |
| 0,25 | 2,5 | 0,994474 | $`5{,}7\times10^{-1}`$ | estável, mas impreciso |
| 0,3 | 3,0 | $`-23{,}16`$ | 24 | **instável** |
| 0,5 | 5,0 | $`-6{,}6\times10^{6}`$ | $`6{,}6\times10^{6}`$ | **instável** |

![Convergência e estabilidade](outputs/refinamento_passo.png)

### Itens 3 e 4: $`Re_s \neq 0`$ e validação com Riccati ($`St = 1`$, $`h = 0{,}01`$)

| $`Re_s`$ | $`v_\infty`$ | $`v^*(t^*=20)`$ RK4 | erro máx $`\lvert v_{RK4} - v_{Riccati}\rvert`$ |
|---|---|---|---|
| 0,1 | 0,965074 | 0,965074 | $`3{,}6\times10^{-11}`$ |
| 0,5 | 0,861002 | 0,861002 | $`5{,}8\times10^{-11}`$ |
| 1 | 0,774852 | 0,774852 | $`9{,}0\times10^{-11}`$ |

Para $`Re_s = 1`$ e outros números de Stokes, o erro máximo é $`9{,}9\times10^{-7}`$ ($`St = 0{,}1`$), $`9{,}0\times10^{-11}`$ ($`St = 1`$) e $`1{,}4\times10^{-13}`$ ($`St = 5`$).

![RK4 x Riccati](outputs/validacao_oseen.png)

### Item 5: desvio em relação a $`Re \to 0`$ ($`St = 1`$)

| $`Re_s`$ | $`v_\infty`$ | queda de $`v_\infty`$ | $`t^*`$ de 99% de $`v_\infty`$ | desvio em $`t^* = 0{,}5`$ | em $`t^* = 2`$ | em $`t^* = 5`$ |
|---|---|---|---|---|---|---|
| 0 | 1,00000 | 0,00% | 4,61 | 0,00% | 0,00% | 0,00% |
| 0,1 | 0,96507 | 3,49% | 4,33 | -0,24% | -1,86% | -3,31% |
| 0,25 | 0,92055 | 7,94% | 4,00 | -0,61% | -4,47% | -7,60% |
| 0,5 | 0,86100 | 13,90% | 3,58 | -1,20% | -8,39% | -13,45% |
| 1 | 0,77485 | 22,51% | 3,04 | -2,37% | -14,99% | -22,02% |

![Desvio em relação a Stokes](outputs/desvio_reynolds.png)

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt).

## 10. Discussão dos itens do enunciado

**Item 1: o RK4 reproduz a solução de Stokes para diferentes $`St`$?**
Sim. Para $`h = 0{,}01`$, o erro máximo vai de $`6\times10^{-6}`$ ($`St = 0{,}05`$) a $`5\times10^{-14}`$ ($`St = 5`$). O erro **cai** quando $`St`$ aumenta, porque o que importa para o RK4 é a razão $`h/St`$ (o passo comparado com o tempo de relaxação): para $`St`$ pequeno a solução muda rápido e o mesmo $`h`$ resolve pior o transiente. O $`St`$ também define a escala de tempo do fenômeno: com $`St`$ pequeno a esfera quase não tem inércia e atinge a velocidade terminal logo ($`St = 0{,}05`$ já em $`t^* \approx 0{,}2`$); com $`St = 5`$ ela ainda está em 98% em $`t^* = 20`$.

**Item 2: como o refinamento do passo afeta a solução?**
O erro cai como $`h^4`$: cada vez que $`h`$ é dividido por 2, o erro é dividido por cerca de 16 (a ordem observada tende a 4,01), tanto para Stokes quanto para Oseen. Isso confirma que a implementação é de quarta ordem. Há dois cuidados. Primeiro, a ordem observada só se aproxima de 4 para $`h`$ pequeno (4,6 e 4,8 nos passos grandes, ainda fora da região assintótica). Segundo, **precisão não é o único limite**: para $`St = 0{,}1`$, passos com $`h/St > 2{,}785`$ fazem o RK4 divergir ($`h = 0{,}3`$ dá $`v^* = -23`$ em vez de 1). Entre $`h/St = 2`$ e $`2{,}785`$ o método é estável, mas o transiente fica mal resolvido (erro máximo de 0,20 a 0,57 em $`v^*`$, que vai de 0 a 1). Na prática, para $`St`$ pequeno o passo é limitado pela estabilidade, e não pela precisão desejada.

**Item 3: como a formulação com $`Re_s \neq 0`$ foi resolvida?**
Trocando só a função $`f(t, v) = (1 - v - \frac{3}{8}Re_s v^2)/St`$. O método RK4 é o mesmo, porque ele é genérico: não sabe nada sobre a física do problema. Isso é o que permite, como diz o enunciado, reaproveitar a mesma estrutura de código para casos sem solução analítica (por exemplo, com a força de Basset).

**Item 4: a solução numérica é confiável?**
Sim, nos dois limites que têm solução exata. Com Stokes, o erro máximo é de $`10^{-11}`$ a $`10^{-14}`$ para $`St \geq 1`$; com Riccati, o erro máximo é de $`10^{-10}`$ ($`St = 1`$, $`Re_s`$ de 0,1 a 1). A validação foi feita em duas etapas, como sugere o enunciado: primeiro o caso mais simples (Stokes) e depois o caso com Oseen. Antes disso, a própria fórmula de Riccati foi conferida de forma independente (seção 11).

**Item 5: como $`Re_s`$ afeta a solução e qual o desvio de $`Re \to 0`$?**
O termo de Oseen é um arrasto extra que cresce com $`v^2`$, então:
- A **velocidade terminal diminui**: $`v_\infty = 2/(1 + \sqrt{1 + 1{,}5Re_s})`$ cai de 1 para 0,965 ($`Re_s = 0{,}1`$), 0,861 (0,5) e 0,775 (1), ou seja, quedas de 3,5%, 13,9% e 22,5%. Para $`Re_s`$ pequeno, $`v_\infty \approx 1 - \frac{3}{8}Re_s`$ (a queda é aproximadamente proporcional a $`Re_s`$; dá 3,75% em $`Re_s = 0{,}1`$, contra 3,49% exatos).
- O **desvio cresce com o tempo**: no início, $`v \approx 0`$ e o termo quadrático é desprezível, então todas as curvas partem com a mesma aceleração $`1/St`$ (desvio de apenas 0,2% a 2,4% em $`t^* = 0{,}5`$). Conforme $`v`$ aumenta, o arrasto de Oseen pesa mais, até o desvio se estabilizar no valor da queda de $`v_\infty`$.
- A esfera **atinge o equilíbrio mais cedo**: o tempo para chegar a 99% do próprio valor terminal cai de 4,61 ($`Re_s = 0`$) para 3,04 ($`Re_s = 1`$), pois o tempo de relaxação perto do equilíbrio é $`St/\sqrt{1 + 1{,}5Re_s}`$ (seção 2.2).
- Em resumo, a aproximação $`Re \to 0`$ só é boa para $`Re_s`$ muito menor que 1: já com $`Re_s = 0{,}1`$ o erro no regime permanente é de 3,5%, e em $`Re_s = 1`$ é de 22,5%. Essa é uma limitação do **modelo** de Stokes, não do método numérico. Por outro lado, a correção de Oseen também só vale para $`Re_s \lesssim 1`$ (enunciado), então os resultados com $`Re_s`$ perto de 1 devem ser lidos como o limite de validade do modelo.

## 11. Validação metodológica

**a) Solução de Stokes.** O RK4 reproduz $`v = 1 - e^{-t/St}`$ com erro máximo entre $`5\times10^{-14}`$ e $`6\times10^{-6}`$ para $`St`$ de 0,05 a 5 (item 1).

**b) Ordem de convergência.** A ordem observada em refinamentos sucessivos tende a $`4{,}01`$, como esperado para o RK4, para Stokes e Oseen (item 2).

**c) Solução de Riccati.** O RK4 reproduz a solução analítica com erro máximo de $`9\times10^{-11}`$ ($`St = 1`$, $`Re_s = 1`$, $`h = 0{,}01`$) (itens 3 e 4).

**d) Conferência da própria solução analítica.** A fórmula do enunciado vinha em um PDF de leitura difícil, então foi verificada de forma independente: a derivada $`dv/dt`$ da solução, calculada por diferença central, foi comparada com o lado direito da EDO. O resíduo máximo é da ordem de $`10^{-11}`$, que é o ruído esperado da derivada numérica. Além disso, a solução de Riccati com $`Re_s = 10^{-12}`$ coincide com a de Stokes ($`1{,}5\times10^{-13}`$) e $`v(0) = 0`$ é satisfeita.

**e) Velocidade terminal.** A velocidade numérica em $`t^* = 20`$ coincide com $`v_\infty`$ da eq. (11) até seis casas decimais para os três valores de $`Re_s`$.

**f) Limites do que foi validado.** A validação cobre o RK4 e a implementação das equações. A modelagem física (Stokes mais Oseen, sem a força de Basset) não é validada aqui contra experimentos: ela vem do enunciado.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Métodos de Runge-Kutta e estabilidade.)
- SOBRAL, Y. D.; OLIVEIRA, T. F.; CUNHA, F. R. On the unsteady forces during the motion of a sedimenting particle. *Powder Technology*, v. 178, p. 129-141, 2007. (Contexto da força de Basset; sedimentação de partícula.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Atividade e Programa para Casa #1*. Brasília: UnB, 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
