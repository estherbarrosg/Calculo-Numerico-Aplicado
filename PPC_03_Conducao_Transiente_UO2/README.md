# PPC 3 - Condução de Calor Transiente 1D em uma Placa de Combustível Nuclear (UO₂)

> Programa Para Casa #3 de Cálculo Numérico Aplicado (ENM0227). Diferenças finitas, esquema **implícito** no tempo e **algoritmo de Thomas** para o sistema tridiagonal. A parte teórica (LU, Thomas, Cholesky, Gauss-Seidel) está na APC3, em [`docs/APC3_Esther_Barros_Gomes.pdf`](docs/APC3_Esther_Barros_Gomes.pdf).

## 1. Resumo operacional

O combustível de um reator nuclear é modelado como uma **meia placa** de UO₂ ($`0 \le x \le L`$) com geração interna de energia $`\dot q`$ (fissão). O centro ($`x = 0`$) é adiabático por simetria, e a superfície ($`x = L`$) é resfriada por convecção. A temperatura começa uniforme e o programa calcula como ela evolui até o regime permanente.

![Esquema da meia placa de UO2 com simetria no centro e convecção na superfície](docs/esquema_placa_uo2.png)

*Figura 1: meia placa de combustível modelada ($`0 \le x \le L`$), com simetria no centro, convecção para o refrigerante na superfície e geração interna uniforme. Os pontos são os 21 nós da malha.*

O programa:

1. resolve o caso **sem geração** ($`\dot q = 0`$) e valida o código contra a **solução exata por séries** (item 1 do enunciado);
2. acrescenta a **geração interna**, com a mesma malha e o mesmo passo de tempo, e valida no regime permanente contra a solução analítica (item 2);
3. gera perfis, mapa de cores e animação (item 3);
4. estuda a convergência (ordem no tempo e no espaço);
5. compara os dados usados com valores de referência de reatores a água pressurizada (item 4, na seção 10).

Dados do problema:

| Grandeza | Símbolo | Valor | Unidade |
|---|---|---|---|
| Condutividade térmica | $`k`$ | 4,0 | W/(m·K) |
| Massa específica | $`\rho`$ | 10 500 | kg/m³ |
| Calor específico | $`c_p`$ | 300 | J/(kg·K) |
| Difusividade térmica | $`\alpha = k/(\rho c_p)`$ | $`1{,}270 \times 10^{-6}`$ | m²/s |
| Geração interna | $`\dot q`$ | $`2{,}0 \times 10^{8}`$ | W/m³ |
| Meia espessura | $`L`$ | 5 | mm |
| Coeficiente de convecção | $`h`$ | 25 000 | W/(m²·K) |
| Temperatura do fluido | $`T_\infty`$ | 300 | °C |
| Temperatura inicial | $`T_{ini}`$ | 300 | °C |
| Malha | $`N`$ nós, $`\Delta x`$ | 21 nós, 0,25 mm | - |
| Passo de tempo e tempo simulado | $`\Delta t`$, $`t_{total}`$ | 0,1 e 60 | s |

## 2. Fundamentação matemática

### Equação governante e condições de contorno

```math
\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2} + \frac{\dot q}{\rho c_p}, \qquad \frac{\partial T}{\partial x}\bigg|_{x=0} = 0, \qquad -k\frac{\partial T}{\partial x}\bigg|_{x=L} = h\,\big(T(L) - T_\infty\big)
```

### Discretização implícita

Com $`T_m^{p}`$ a temperatura do nó $`m`$ no passo $`p`$, aplica-se a diferença para frente no tempo e a central de segunda ordem no espaço, avaliada no instante **novo** ($`p+1`$). Definindo

```math
Fo = \frac{\alpha\,\Delta t}{\Delta x^2}, \qquad Bi_{malha} = \frac{h\,\Delta x}{k}, \qquad A = \frac{\dot q\,\Delta t}{\rho c_p}
```

as equações de cada nó (0 é o centro, $`N-1`$ é a superfície) são:

| Nó | Equação |
|---|---|
| Interno ($`1 \le m \le N-2`$) | $`(1 + 2Fo)\,T_m^{p+1} - Fo\,(T_{m-1}^{p+1} + T_{m+1}^{p+1}) = T_m^{p} + A`$ |
| Centro ($`m = 0`$, simetria) | $`(1 + 2Fo)\,T_0^{p+1} - 2Fo\,T_1^{p+1} = T_0^{p} + A`$ |
| Superfície ($`m = N-1`$, convecção) | $`(1 + 2Fo + 2Fo\,Bi_{malha})\,T_{N-1}^{p+1} - 2Fo\,T_{N-2}^{p+1} = T_{N-1}^{p} + 2Fo\,Bi_{malha}\,T_\infty + A`$ |

O nó do centro é tratado como um nó interno cujo vizinho da esquerda é a imagem espelhada do da direita. O nó da superfície vem do balanço de energia em meio volume de controle (eqs. 69 a 71 do enunciado).

> **Nota sobre o termo de geração.** O enunciado escreve $`A = \dot q/(\rho c_p)`$, mas a eq. (66) multiplicada por $`\Delta t`$ leva a $`A = \dot q\,\Delta t/(\rho c_p)`$, que tem unidade de temperatura (°C), como os outros termos do lado direito. É a forma usada no código. Ela coincide com $`Fo\,\dot q\,\Delta x^2/k`$, a forma que aparece no balanço de energia do nó da superfície (eq. 70). A validação em regime permanente (seção 11) confirma essa escolha.

### Sistema tridiagonal e algoritmo de Thomas

Em cada passo resolve-se $`[A]\{T^{p+1}\} = \{b\}`$, com $`[A]`$ tridiagonal de diagonais $`e`$ (inferior), $`f`$ (principal) e $`g`$ (superior). Como $`Fo`$ e $`Bi_{malha}`$ não mudam no tempo, **$`[A]`$ é constante** e o código faz a decomposição $`[L][U]`$ uma única vez. A cada passo só se repetem as substituições progressiva e regressiva, que custam $`O(N)`$ operações. O algoritmo de Thomas é a decomposição $`LU`$ aproveitando os zeros da matriz.

### Estabilidade

Com os dados do problema, $`Fo = 2{,}03`$. Pelo critério de estabilidade do esquema explícito ($`Fo \le 1/2`$ para nós internos), o passo $`\Delta t = 0{,}1`$ s não poderia ser usado nele, e o passo máximo seria da ordem de 0,025 s. O esquema implícito não tem esse limite de estabilidade; o preço é resolver um sistema linear por passo. (Este é um argumento de estabilidade; o esquema explícito não foi executado.)

### Solução exata sem geração (validação)

Para $`\dot q = 0`$ e $`\theta = (T - T_\infty)/(T_i - T_\infty)`$, a separação de variáveis dá

```math
\theta(x^*, Fo_L) = \sum_{n=1}^{\infty} \frac{4\sin\lambda_n}{2\lambda_n + \sin 2\lambda_n}\cos(\lambda_n x^*)\,e^{-\lambda_n^2 Fo_L}, \qquad \lambda_n \tan\lambda_n = Bi
```

com $`x^* = x/L`$, $`Fo_L = \alpha t/L^2`$ e $`Bi = hL/k = 31{,}25`$ (o Biot da **placa**, diferente do $`Bi_{malha}`$ que entra na matriz). Os autovalores são calculados por **bisseção** em $`F(\lambda) = \lambda\sin\lambda - Bi\cos\lambda`$, que tem as mesmas raízes e não tem a singularidade da tangente. A $`n`$-ésima raiz está no intervalo $`(n\pi, n\pi + \pi/2)`$. A série usa 100 termos.

### Solução analítica em regime permanente (validação)

Com $`\partial T/\partial t = 0`$, integrando $`k\,T'' = -\dot q`$ com $`T'(0) = 0`$ e a convecção em $`x = L`$:

```math
T(x) = T_\infty + \frac{\dot q L}{h} + \frac{\dot q\,(L^2 - x^2)}{2k}
```

Para os dados do problema: $`T_{centro} = 965{,}00`$ °C e $`T_{superf} = 340{,}00`$ °C.

## 3. Algoritmo implementado

1. **Dados e números da malha.** `numeros_da_malha` calcula $`\Delta x`$, $`Fo`$ e $`Bi_{malha}`$.
2. **Montagem de $`[A]`$.** `montar_matriz` devolve as diagonais $`e`$, $`f`$, $`g`$ (válidas para todos os passos).
3. **Fatoração.** `thomas_fatorar` calcula, para $`k = 1, \dots, N-1`$, $`e_k \leftarrow e_k / f_{k-1}`$ e $`f_k \leftarrow f_k - e_k\,g_{k-1}`$.
4. **Laço no tempo.** Para cada passo: `montar_termos_independentes` monta $`\{b\}`$ com as temperaturas do instante anterior, e `thomas_resolver` faz $`d_k = b_k - e_k d_{k-1}`$ (progressiva) e $`T_{N-1} = d_{N-1}/f_{N-1}`$, $`T_k = (d_k - g_k T_{k+1})/f_k`$ (regressiva).
5. **Histórico.** `simular` devolve `posicoes`, `tempos` e `historico[i][j]` (instante $`i`$, nó $`j`$).
6. **Validação.** `main.py` compara com `solucoes_analiticas.py`, estuda o refinamento e escreve o relatório.

## 4. Organização da pasta

```
PPC_03_Conducao_Transiente_UO2/
├── README.md                    Este arquivo
├── main.py                      Script principal: validação, refinamento, ordens e caso principal
├── problema_combustivel.py      Propriedades, geometria, malha e números adimensionais; sem método numérico
├── placa_transiente.py          Diferenças finitas implícitas (matriz, termos independentes, laço no tempo)
├── algoritmo_thomas.py          Algoritmo de Thomas (genérico, serve para qualquer matriz tridiagonal)
├── solucoes_analiticas.py       Série exata (q = 0) e solução em regime permanente; só para validar
├── graficos.py                  Gera as figuras e a animação de outputs/ (usa matplotlib)
├── docs/
│   ├── APC3_Esther_Barros_Gomes.pdf   Parte teórica (APC3) resolvida
│   └── esquema_placa_uo2.png          Esquema do problema (Figura 1 deste README)
└── outputs/
    ├── resultados.txt                 Relatório gerado pelo main.py
    ├── validacao_sem_geracao.png      Perfis numéricos x exatos e erro no tempo (q = 0)
    ├── perfis_com_geracao.png         Perfis em vários instantes e evolução do centro e da superfície
    ├── campo_termico.png              Mapa de cores posição x tempo
    ├── ordens_de_convergencia.png     Erro x dt (ordem 1) e erro x dx (ordem 2)
    └── evolucao_temperatura.gif       Animação do perfil de temperatura
```

## 5. Dicionário de variáveis

### `problema_combustivel.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `condutividade_termica` | $`k`$ | W/(m·K) | float |
| `massa_especifica` | $`\rho`$ | kg/m³ | float |
| `calor_especifico` | $`c_p`$ | J/(kg·K) | float |
| `geracao_interna` | $`\dot q`$ | W/m³ | float |
| `difusividade_termica` | $`\alpha = k/(\rho c_p)`$ | m²/s | float |
| `meia_espessura` | $`L`$ | m | float |
| `coeficiente_conveccao` | $`h`$ | W/(m²·K) | float |
| `temperatura_fluido` | $`T_\infty`$ | °C | float |
| `temperatura_inicial` | temperatura uniforme em $`t = 0`$ no caso com geração | °C | float |
| `biot_da_placa` | $`Bi = hL/k`$ | - | float |
| `temperatura_inicial_validacao` | $`T_i`$ da validação sem geração (600 °C; precisa ser diferente de $`T_\infty`$) | °C | float |
| `numero_de_nos` | $`N`$, nós da malha do caso principal | - | int |
| `passo_de_tempo` | $`\Delta t`$ | s | float |
| `tempo_total` | tempo físico simulado | s | float |
| `n_nos`, `passo` (argumentos de `numeros_da_malha`) | número de nós e $`\Delta t`$ recebidos | - e s | int, float |
| `dx` | $`\Delta x = L/(N-1)`$ | m | float |
| `fourier_malha` | $`Fo = \alpha\Delta t/\Delta x^2`$ | - | float |
| `biot_malha` | $`Bi_{malha} = h\Delta x/k`$ | - | float |

### `algoritmo_thomas.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `e`, `f`, `g` | diagonais inferior, principal e superior (`e[0]` e `g[n-1]` não são usados) | - | list de float |
| `e_lu`, `f_lu` | fatores de $`[L]`$ e diagonal de $`[U]`$ | - | list de float |
| `r` | termos independentes | - | list de float |
| `n` | ordem do sistema | - | int |
| `k` | índice de linha nos laços | - | int |
| `d` | vetor intermediário da substituição progressiva | - | list de float |
| `x` | solução do sistema | - | list de float |

### `placa_transiente.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `geracao` | $`\dot q`$ recebido pela simulação | W/m³ | float |
| `temperatura_inicial_uniforme` | $`T`$ em $`t = 0`$ | °C | float |
| `tempo_final` | tempo simulado | s | float |
| `temperaturas` | $`T`$ nó a nó no instante atual | °C | list de float |
| `termo_geracao` | $`A = \dot q\Delta t/(\rho c_p)`$ | °C | float |
| `b` | vetor de termos independentes $`\{b\}`$ | °C | list de float |
| `numero_de_passos` | quantidade de passos de tempo | - | int |
| `posicoes` | posição de cada nó a partir do centro | m | list de float |
| `tempos` | instante de cada passo | s | list de float |
| `historico` | `historico[i][j]`: temperatura no instante $`i`$, nó $`j`$ | °C | list de listas |

### `solucoes_analiticas.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `margem_do_intervalo` | afasta a bisseção dos extremos $`n\pi`$ e $`n\pi + \pi/2`$ | rad | float |
| `tolerancia_da_raiz` | largura do intervalo em que a bisseção para | rad | float |
| `max_iteracoes_bissecao` | limite de iterações por raiz | - | int |
| `biot`, `n_termos` | $`Bi`$ da placa e número de raízes a calcular | - | float, int |
| `limite_inferior`, `limite_superior`, `ponto_medio` | extremos e ponto médio da bisseção | rad | float |
| `f_inferior`, `f_medio` | $`F(\lambda)`$ nesses pontos | - | float |
| `raizes` / `autovalores` | $`\lambda_n`$, em ordem crescente | rad | list de float |
| `fourier` | $`Fo_L = \alpha t/L^2`$ | - | float |
| `coeficientes` | $`4\sin\lambda_n/(2\lambda_n + \sin 2\lambda_n)`$ | - | list de float |
| `soma` | valor da série em um ponto ($`\theta`$) | - | float |

### `main.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `numero_de_termos_serie` | termos da série exata (100) | - | int |
| `instantes_tabela_erro` | instantes da tabela de erro sem geração | s | list de float |
| `tempo_de_corte_erro` | instante depois do qual o erro é reportado separadamente (5 s) | s | float |
| `fatores_de_refinamento` | fatores $`f`$: $`\Delta x`$ cai por $`1/f`$ e $`\Delta t`$ por $`1/f^2`$ | - | tupla de int |
| `tempo_do_refinamento` | instante em que o erro do refinamento é medido (10 s) | s | float |
| `constantes_de_tempo_ate_permanente` | a simulação longa dura isto vezes $`L^2/\alpha`$ (20) | - | float |
| `instantes_tabela_resultado` | instantes da tabela do caso principal | s | list de float |
| `fracoes_do_degrau` | frações da subida de $`T_{centro}`$ usadas para medir tempos | - | list de float |
| `nos_para_ordem_no_tempo`, `passos_para_ordem_no_tempo` | malha fina fixa (161 nós) e passos de tempo do estudo de ordem no tempo | -, s | int, list |
| `passo_para_ordem_no_espaco`, `nos_para_ordem_no_espaco` | $`\Delta t`$ pequeno fixo ($`10^{-4}`$ s) e malhas do estudo de ordem no espaço | s, - | float, list |
| `simulado`, `exato` | perfis comparados em `erro_maximo` | °C | list de float |
| `erros_por_passo` | erro máximo em cada instante (o item 0 é `None`: não há solução exata em $`t = 0`$) | °C | list |
| `maior_erro`, `tempo_do_maior` | maior erro sem geração e seu instante | °C, s | float |
| `tempo_difusivo`, `tau_dominante` | $`L^2/\alpha`$ e $`\tau_1 = L^2/(\alpha\lambda_1^2)`$ | s | float |
| `centro_permanente`, `superficie_permanente` | temperaturas analíticas em regime permanente | °C | float |
| `subida_total` | $`T_{centro,perm} - T_{ini}`$ | °C | float |
| `relatorio` | linhas de texto do relatório | - | list de str |

### `graficos.py`

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `CORES` | paleta categórica em ordem fixa | - | list de str |
| `ESPESSURA_LINHA` | espessura das linhas dos gráficos | pt | float |
| `instantes_validacao`, `instantes_perfis` | instantes dos perfis das figuras | s | list de float |
| `passo_de_exibicao_gif` | de quantos em quantos passos um quadro é gravado nos primeiros 10 s | - | int |
| `quadros` | índices dos passos usados como quadros do GIF | - | list de int |

## 6. Dependências e bibliotecas

- `main.py`, `problema_combustivel.py`, `placa_transiente.py`, `algoritmo_thomas.py` e `solucoes_analiticas.py`: apenas a biblioteca padrão do Python 3 (`math` e `os`). O sistema linear é resolvido pelo algoritmo de Thomas implementado aqui, e nenhum solver ou integrador pronto é usado. Os vetores são listas Python, e o `numpy` não é necessário.
- `graficos.py`: **matplotlib** (`pip install matplotlib`), usado somente para os gráficos. A animação usa o gravador GIF do próprio matplotlib (Pillow, que o acompanha).

## 7. Entradas e saídas (I/O)

**Entradas:** não há arquivos de entrada. Os dados físicos e a discretização do caso principal ficam no início de `problema_combustivel.py`; a configuração das análises (instantes das tabelas, fatores de refinamento, número de termos da série) fica no início de `main.py`.

**Saídas:**
- Console: dados e números adimensionais; validação sem geração; validação em regime permanente; refinamento; ordens de convergência; caso principal.
- `outputs/resultados.txt`: o mesmo relatório do console.
- `outputs/*.png` e `outputs/evolucao_temperatura.gif`: figuras e animação geradas por `graficos.py`.

## 8. Procedimentos de execução

Dentro da pasta `PPC_03_Conducao_Transiente_UO2`:

```bash
python main.py       # roda as análises e gera outputs/resultados.txt
python graficos.py   # gera as figuras e a animação em outputs/
```

Também funciona a partir da raiz do repositório (por exemplo, `python PPC_03_Conducao_Transiente_UO2/main.py`); as saídas são sempre salvas na pasta `outputs/` do PPC3. O `main.py` leva alguns segundos (os estudos de refinamento resolvem várias malhas), e o `graficos.py` leva um pouco mais por causa da animação.

## 9. Resultados

Com geração, malha de 21 nós e $`\Delta t = 0{,}1`$ s:

| $`t`$ (s) | $`T_{centro}`$ (°C) | $`T_{superf}`$ (°C) | $`T_{centro}`$ / $`T_{perm}`$ |
|---|---|---|---|
| 0 | 300,0 | 300,0 | 0,00% |
| 1 | 363,4 | 308,9 | 9,53% |
| 3 | 483,1 | 316,3 | 27,54% |
| 5 | 582,8 | 321,4 | 42,53% |
| 10 | 751,9 | 329,6 | 67,96% |
| 30 | 944,5 | 339,0 | 96,91% |
| 60 | 964,4 | 340,0 | 99,91% |

A coluna da direita mede a fração da subida total de $`T_{centro}`$ (de 300 °C até 965 °C). A constante de tempo do primeiro modo é $`\tau_1 = L^2/(\alpha\lambda_1^2) = 8{,}50`$ s; o centro completa 63,2% da subida em 8,9 s, 95% em 25,9 s e 99% em 39,7 s. Em regime permanente, o gradiente centro-superfície é de 625 °C.

![Perfis de temperatura e evolução temporal](outputs/perfis_com_geracao.png)

![Campo térmico](outputs/campo_termico.png)

![Validação sem geração](outputs/validacao_sem_geracao.png)

Relatório completo em [`outputs/resultados.txt`](outputs/resultados.txt). A animação está em [`outputs/evolucao_temperatura.gif`](outputs/evolucao_temperatura.gif).

## 10. Questões do enunciado

**Item 1. Programa sem geração, validado contra a solução exata, com Thomas e esquema implícito.**
O mesmo `simular` é chamado com `geracao = 0` e $`T_i = 600`$ °C ($`T_\infty = 300`$ °C). O erro máximo contra a série de 100 termos é de **29,36 °C no primeiro passo ($`t = 0{,}1`$ s)** e cai rapidamente:

| $`t`$ (s) | 0,1 | 0,5 | 1 | 2 | 5 | 10 | 20 | 60 |
|---|---|---|---|---|---|---|---|---|
| Erro máx. (°C) | 29,36 | 7,79 | 4,09 | 2,01 | 0,63 | 0,82 | 0,52 | 0,015 |

Para $`t \ge 5`$ s o erro máximo é 0,82 °C, cerca de 0,27% do salto inicial ($`T_i - T_\infty = 300`$ °C). O erro grande no primeiro passo é esperado: a condição inicial é **descontínua** (a placa está a 600 °C e a superfície passa a "ver" um fluido a 300 °C com $`Bi = 31`$). A solução exata forma em $`t = 0{,}1`$ s uma camada limite mais fina que o espaçamento $`\Delta x = 0{,}25`$ mm, que a malha não resolve, e o Euler implícito de primeira ordem alisa essa região. O erro não é monotônico (0,63 °C em 5 s e 0,82 °C em 10 s): o erro temporal do Euler implícito de um modo que decai como $`e^{-t/\tau}`$ é proporcional a $`(\Delta t/\tau^2)\,t\,e^{-t/\tau}`$, que passa por um máximo perto de $`t = \tau_1 = 8{,}5`$ s, o que é compatível com a tabela. O estudo de ordem (item "Convergência" abaixo) confirma que, em $`t = 10`$ s, o erro é predominantemente temporal.

**Item 2. Acrescentar a geração com a mesma malha e passo; validar no limite $`\dot q \to 0`$.**
A geração entra apenas como o termo $`A`$ em $`\{b\}`$; a matriz $`[A]`$ e a malha (21 nós, $`\Delta t = 0{,}1`$ s) são as mesmas. O limite $`\dot q \to 0`$ é o próprio item 1, pois `simular(0.0, ...)` roda exatamente o código do caso com geração. Além disso, para $`t = 394`$ s ($`20\,L^2/\alpha`$) a solução numérica com geração coincide com a analítica em regime permanente: $`T_{centro} = 965{,}0000`$ °C e $`T_{superf} = 340{,}0000`$ °C, com erro máximo de $`2{,}5 \times 10^{-12}`$ °C. Esse erro é praticamente de arredondamento porque o perfil permanente é um polinômio de segunda ordem, e o esquema de diferenças centrais é exato para ele (a equação do nó da superfície também é satisfeita exatamente). Portanto, essa comparação valida a montagem da matriz, as condições de contorno e o termo de geração, mas **não mede o erro de truncamento**; isso é feito no item 1 e no estudo de convergência.

**Item 3. Formas de representação visual.**
Foram feitas quatro: (a) **perfis** de temperatura em vários instantes, com o regime permanente tracejado (`perfis_com_geracao.png`, esquerda); (b) **curvas de evolução** do centro e da superfície no tempo (`perfis_com_geracao.png`, direita); (c) **mapa de cores** posição × tempo com colormap sequencial `inferno` (`campo_termico.png`); (d) **animação** GIF do perfil (`evolucao_temperatura.gif`, 76 quadros, mais densos nos primeiros 10 s, quando a evolução é rápida). Para a validação, `validacao_sem_geracao.png` sobrepõe os perfis numéricos aos exatos e mostra o erro máximo no tempo, e `ordens_de_convergencia.png` mostra as retas de inclinação 1 e 2.

**Item 4. Valores realistas para o contexto de aplicação.**
A tabela compara os dados usados com valores de referência de reatores a água pressurizada (PWR) encontrados em material de cursos de engenharia nuclear e em relatórios técnicos. São ordens de grandeza para comparação, **não dados de projeto**, e os documentos foram consultados apenas nos trechos que a busca retornou.

| Grandeza | Usado aqui | Referência consultada | Comentário |
|---|---|---|---|
| $`k`$ do UO₂ | 4,0 W/(m·K) | 2,16 e 3,01 W/(m·K) em exercícios de PWR [1][2] | $`k`$ do UO₂ varia com a temperatura e é baixo em operação; com $`k`$ menor o centro seria **mais quente** ($`\Delta T \propto 1/k`$) |
| $`h`$ do refrigerante | 25 000 W/(m²·K) | 28 400 W/(m²·K) [1] | mesma ordem de grandeza |
| $`T_\infty`$ | 300 °C | 278 °C na entrada [2]; 307,5 °C no fluido [1] | coerente com água de reator PWR |
| Raio da pastilha | placa de meia espessura 5 mm | 4,7 mm [1]; diâmetro do tarugo de combustível 9,5 mm [2] | a escala do problema é realista |
| Potência linear $`q'`$ | equivale a ≈ 13,9 kW/m | 44 kW/m no centro do núcleo [2]; até 60 kW/m em ensaios de início de vida [3] | o valor usado é uma fração dos valores de pico |
| Geração volumétrica | $`2{,}0 \times 10^{8}`$ W/m³ | ≈ $`6{,}3 \times 10^{8}`$ W/m³ se $`q' = 44`$ kW/m e raio 4,7 mm | mesma ordem; o valor do problema é cerca de um terço |
| Temperatura do centro | 965 °C | - | plausível para esta potência, mas o combustível real tem $`k(T)`$ decrescente com a temperatura, folga pastilha-revestimento e revestimento, que **não estão no modelo** |

Os valores "equivale a" e "≈" são contas minhas: $`q' = \dot q\,\pi R^2`$ com $`R = 4{,}7`$ mm e $`\dot q = 2{,}0 \times 10^8`$ W/m³ dá 13,9 kW/m, e $`\dot q = q'/(\pi R^2)`$ com $`q' = 44`$ kW/m dá $`6{,}3 \times 10^8`$ W/m³. Elas misturam duas fontes diferentes, então servem só para a ordem de grandeza.

Duas limitações do modelo, relevantes para a aplicação: (i) a pastilha real é **cilíndrica**, e para um cilindro a queda de temperatura centro-superfície é $`\dot q R^2/(4k)`$, metade da da placa com a mesma espessura característica, $`\dot q L^2/(2k)`$; (ii) o modelo não inclui o revestimento, a folga de hélio nem a variação das propriedades com a temperatura. Não conferi $`\rho`$ e $`c_p`$ contra uma tabela; foram mantidos os valores do enunciado.

**Convergência (análise adicional).**
- *Refinamento combinado* (erro em $`t = 10`$ s, $`\Delta x`$ cai por $`1/f`$ e $`\Delta t`$ por $`1/f^2`$): o erro cai de 0,817 para 0,205 e 0,0513 °C, razão **4,0** a cada passo.
- *Ordem no tempo* (malha fina fixa de 161 nós, $`\Delta t`$ cai à metade): razão 1,99 a 2,00, isto é, **ordem 1**, a esperada do Euler implícito.
- *Ordem no espaço* ($`\Delta t = 10^{-4}`$ s, $`\Delta x`$ cai à metade): razão 3,76, 3,71 e 3,19, isto é, ordem próxima de **2**, a esperada das diferenças centrais. A razão do último refinamento cai porque o erro temporal residual com $`\Delta t = 10^{-4}`$ s ($`\approx 8 \times 10^{-4}`$ °C, extrapolando a tabela do tempo) já é comparável ao erro espacial da malha de 41 nós (0,0030 °C).

![Ordens de convergência](outputs/ordens_de_convergencia.png)

## 11. Validação metodológica

**a) Contra a solução exata ($`\dot q = 0`$).** Erro máximo de 0,82 °C para $`t \ge 5`$ s com 21 nós e $`\Delta t = 0{,}1`$ s; o erro inicial (29,4 °C) vem da condição inicial descontínua, como explicado no item 1.

**b) Limite $`\dot q \to 0`$.** O mesmo código, com `geracao = 0`, é o do item 1.

**c) Regime permanente com geração.** Erro de $`2{,}5 \times 10^{-12}`$ °C contra a solução analítica; valida o termo $`A = \dot q\Delta t/(\rho c_p)`$ (com a forma do enunciado, $`\dot q/(\rho c_p)`$, o regime permanente estaria errado).

**d) Ordem de convergência.** Ordem 1 no tempo e ordem 2 no espaço, como previsto para Euler implícito com diferenças centrais.

**e) Autovalores da série.** Para os 20 primeiros, $`\lvert\lambda\tan\lambda - Bi\rvert / Bi`$ é de no máximo $`2 \times 10^{-14}`$. O primeiro vale $`\lambda_1 = 1{,}52213`$, próximo de $`\pi/2`$, como esperado para $`Bi`$ alto.

**f) Algoritmo de Thomas.** O resíduo máximo $`\lVert [A]\{T\} - \{b\}\rVert_\infty`$ de um passo, com a solução do Thomas e um vetor de teste arbitrário, é de $`4{,}5 \times 10^{-13}`$.

**g) Estabilidade.** Com $`Fo = 2{,}03`$, bem acima do limite do esquema explícito, os perfis do caso principal permanecem entre 300 °C e o regime permanente, sem oscilações.

## 12. Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Sistemas lineares, decomposição $`LU`$ e sistemas tridiagonais; equações diferenciais parciais parabólicas.)
- GONTIJO, Rafael Gabler. *Atividade e Programa para Casa #3*. Brasília: Universidade de Brasília, Departamento de Engenharia Mecânica, 7 maio 2026. Material da disciplina Cálculo Numérico Aplicado (ENM0227).
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Condução transiente em parede plana com convecção; soluções por séries e números de Biot e Fourier.)
- [1] BRIGHAM YOUNG UNIVERSITY. *CHE 612: homework 6*. Provo: BYU, 2024. Disponível em: <https://www.et.byu.edu/~mjm82/che612/Winter2024/Homework/Homework_6.pdf>.
- [2] MASSACHUSETTS INSTITUTE OF TECHNOLOGY. *22.39 Integration of reactor design, operations, and safety: homework 1*. Cambridge: MIT OpenCourseWare, 2006. Disponível em: <https://ocw.mit.edu/courses/22-39-integration-of-reactor-design-operations-and-safety-fall-2006/72d69b2a95ed4c1a51adfd4833337468_hw1.pdf>. Acesso em: 10 dez. 2026.
- [3] PORTER, I. E. et al. *FAST-1.0: integral assessment*. Richland: Pacific Northwest National Laboratory, 2020. Relatório PNNL-29727. Disponível em: <https://www.nrc.gov/docs/ML2009/ML20099A089.pdf>. Acesso em: 10 dez. 2026.
