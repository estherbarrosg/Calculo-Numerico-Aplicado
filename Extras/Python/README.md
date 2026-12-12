# Extras em Python

Programas de estudo em Python, feitos por iniciativa própria (não são PPCs nem atividades da disciplina). Todos usam métodos escritos à mão, gravam as saídas em `outputs/` e são validados contra uma referência conhecida.

| Programa | Problema | Métodos |
|---|---|---|
| [`bomba_centrifuga/`](bomba_centrifuga) | Seleção e operação de uma bomba centrífuga | Eliminação gaussiana com pivoteamento, razão áurea, falsa posição, Bairstow, Newton-Raphson, secante e interpolação quadrática |
| [`bairstow_generico.py`](bairstow_generico.py) | Fatores quadráticos de $`x^5 - 1`$ | Bairstow e fractal de Bairstow |
| [`razao_aurea_interpolacao_quadratica.py`](razao_aurea_interpolacao_quadratica.py) | Mínimo de funções de teste | Razão áurea e interpolação quadrática |
| [`placa_retangular_gauss_seidel.py`](placa_retangular_gauss_seidel.py) | Placa retangular com quatro temperaturas de borda | Gauss-Seidel na malha (equação de Laplace) |

O programa da bomba é dividido em módulos e tem README próprio: [`bomba_centrifuga/README.md`](bomba_centrifuga/README.md). Os outros três são arquivos únicos, documentados abaixo.

## Organização da pasta

```
Python/
├── README.md                                Este arquivo
├── bomba_centrifuga/                        Programa da bomba (main.py, problema_bomba.py, metodos_numericos.py, outputs/)
├── bairstow_generico.py                     Bairstow e fractal de Bairstow
├── razao_aurea_interpolacao_quadratica.py   Otimização 1D genérica
├── placa_retangular_gauss_seidel.py         Placa retangular por Gauss-Seidel
└── outputs/
    ├── fractal_bairstow.png                 Gerado por bairstow_generico.py
    └── temperaturas_h<h>.txt                Malhas geradas por placa_retangular_gauss_seidel.py
```

## Dependências e execução

- **Python 3**. `bairstow_generico.py` usa `numpy` (malha do plano e matriz de iterações) e `matplotlib` (figura); `placa_retangular_gauss_seidel.py` usa `numpy` (malha de temperaturas). Os outros só usam a biblioteca padrão. Instalação: `pip install numpy matplotlib`.
- Execução, de dentro desta pasta:

```bash
cd Extras/Python
python bairstow_generico.py                     # cerca de 10 s (malha 300 x 300)
python razao_aurea_interpolacao_quadratica.py
python placa_retangular_gauss_seidel.py
```

---

## `bairstow_generico.py`: Bairstow e fractal de Bairstow

**Problema.** Achar um fator quadrático $`x^2 - rx - s`$ de $`P(x) = x^5 - 1`$ e mapear, no plano dos chutes iniciais $`(r_0, s_0) \in [-2, 2]^2`$, quantas iterações o método leva para convergir a partir de cada chute.

**Método.** Para o fator atual, duas divisões sintéticas dão os coeficientes $`b_i`$ (quociente e resto) e $`c_i`$ (derivadas parciais):

```math
b_i = a_i + r\,b_{i+1} + s\,b_{i+2}, \qquad c_i = b_i + r\,c_{i+1} + s\,c_{i+2}
```

e a correção de Newton zera o resto $`(b_1, b_0)`$:

```math
\begin{bmatrix} c_2 & c_3 \\ c_1 & c_2 \end{bmatrix} \begin{Bmatrix} \Delta r \\ \Delta s \end{Bmatrix} = \begin{Bmatrix} -b_1 \\ -b_0 \end{Bmatrix}
```

resolvida pela regra de Cramer. O método para quando $`|\Delta r/r|`$ e $`|\Delta s/s|`$ ficam abaixo da tolerância ($`10^{-4}`$ na varredura). O fractal é a matriz 300 x 300 com o número de iterações de cada chute; os que não convergem em 40 iterações recebem a cor do valor máximo.

**Dicionário de variáveis.**

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `a` | coeficientes de $`P(x)`$, do termo independente ao de maior grau | - | list de float |
| `r0`, `s0` / `r`, `s` | chute inicial e valor atual do fator $`x^2 - rx - s`$ | - | float |
| `b`, `c` | coeficientes das duas divisões sintéticas | - | list de float |
| `det`, `dr`, `ds` | determinante do sistema 2 x 2 e correções de Newton | - | float |
| `erro_r`, `erro_s` | correções relativas, usadas no critério de parada | - | float |
| `r_vals`, `s_vals` | valores de $`r_0`$ e $`s_0`$ da varredura | - | numpy array |
| `mapa_fractal` | iterações até convergir para cada chute (linha = $`s_0`$, coluna = $`r_0`$) | - | numpy array 2D |
| `pasta_saidas` | caminho da pasta `outputs/` | - | str |

**Saída.** `outputs/fractal_bairstow.png`.

![Fractal de Bairstow de x^5 - 1](outputs/fractal_bairstow.png)

**Validação.** Os fatores reais de $`x^5 - 1`$ são conhecidos: $`x^5 - 1 = (x - 1)(x^2 + 1{,}618x + 1)(x^2 - 0{,}618x + 1)`$, isto é, $`(r, s) = (-1{,}618;\ -1)`$ e $`(0{,}618;\ -1)`$. Na varredura, 56,9% dos chutes convergem, e **todos** para um desses dois fatores (38 819 e 12 348 chutes). As faixas escuras do fractal são as bacias de convergência em torno deles. As raízes de cada fator satisfazem $`|z^5 - 1| < 10^{-15}`$.

> **Correção feita na padronização.** Na versão original, o lado direito do sistema de Newton estava com o sinal trocado (o código resolvia $`J\,\Delta = +b`$ em vez de $`J\,\Delta = -b`$). Com isso, o método se afastava da raiz e nenhum chute convergia: a figura saía com uma cor só. Com o sinal corrigido, aparecem as bacias de convergência acima.

---

## `razao_aurea_interpolacao_quadratica.py`: otimização unidimensional genérica

**Problema.** Achar o mínimo de funções de teste com mínimo conhecido: $`f(x) = (x - 2)^2 + 1`$ em $`[0, 5]`$ pela razão áurea e $`f(x) = x^2 - 4x + 4`$ a partir dos pontos 0, 1 e 5 pela interpolação quadrática.

**Métodos.**
- *Razão áurea:* dois pontos internos $`x_1 = b - \varphi(b - a)`$ e $`x_2 = a + \varphi(b - a)`$, com $`\varphi = (\sqrt5 - 1)/2`$. A cada iteração o intervalo encolhe pelo fator $`\varphi`$ e um dos pontos é reaproveitado (uma avaliação nova por iteração). O parâmetro `minimizacao` escolhe entre mínimo e máximo.
- *Interpolação quadrática:* o vértice da parábola pelos três pontos,

```math
x_3 = \frac{f_0(x_1^2 - x_2^2) + f_1(x_2^2 - x_0^2) + f_2(x_0^2 - x_1^2)}{2\,[f_0(x_1 - x_2) + f_1(x_2 - x_0) + f_2(x_0 - x_1)]}
```

substitui um dos pontos, mantendo o menor valor de $`f`$ no meio. O método para quando o vértice muda menos que a tolerância entre duas iterações.

**Dicionário de variáveis.**

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `f` | função a otimizar | - | função |
| `a`, `b` | extremos do intervalo da razão áurea | - | float |
| `phi` | razão áurea $`(\sqrt5 - 1)/2`$ | - | float |
| `x1`, `x2`, `f1`, `f2` | pontos internos e seus valores (razão áurea) | - | float |
| `minimizacao` | `True` para mínimo, `False` para máximo | - | bool |
| `x0`, `x1`, `x2`, `x3` | três pontos da parábola e o vértice novo (interpolação) | - | float |
| `num`, `den` | numerador e denominador da fórmula do vértice | - | float |
| `x3_anterior`, `erro` | vértice da iteração anterior e a variação do vértice | - | float |
| `tol`, `max_iter` | tolerância e limite de iterações | -, - | float, int |

**Saída.** Só no console: a tabela de iterações de cada método e o ponto ótimo.

**Validação.** As duas funções têm mínimo exato em $`x = 2`$. A razão áurea para em 29 iterações com $`x = 2{,}00000191`$, dentro da tolerância ($`b - a < 10^{-5}`$, isto é, erro de no máximo $`5\times10^{-6}`$). Esse número de iterações é o esperado: o intervalo de largura 5 precisa encolher 28 vezes pelo fator 0,618 para ficar abaixo de $`10^{-5}`$. A interpolação quadrática acerta $`x = 2{,}00000000`$ na primeira iteração, como deve acontecer quando a própria função é uma parábola, e para na segunda, quando o vértice não muda mais.

---

## `placa_retangular_gauss_seidel.py`: placa retangular por Gauss-Seidel

**Problema.** Temperatura em regime permanente em uma placa de 2 m x 1 m, sem geração de calor (equação de Laplace $`\nabla^2 T = 0`$), com a borda esquerda a 100 °C, o topo a 50 °C e a base e a direita a 0 °C. Malhas com $`h`$ = 0,25; 0,125 e 0,0625 m.

**Método.** Diferenças finitas centradas nos nós internos, resolvidas por Gauss-Seidel sem montar a matriz: cada nó recebe a média dos quatro vizinhos, já usando os valores atualizados na mesma varredura,

```math
T_{i,j} = \frac{T_{i-1,j} + T_{i+1,j} + T_{i,j-1} + T_{i,j+1}}{4}
```

até a maior variação de uma varredura ficar abaixo de $`10^{-6}`$ °C. Depois o programa confere o resíduo $`\max|4T_{i,j} - \sum T_{viz}|`$.

**Dicionário de variáveis.**

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `h` | espaçamento da malha | m | float |
| `Lx`, `Ly` | dimensões da placa | m | float |
| `T_superior`, `T_inferior`, `T_esquerda`, `T_direita` | temperaturas das bordas | °C | float |
| `T_inicial` | chute inicial dos nós internos | °C | float |
| `nx`, `ny` | número de nós internos em x e em y | - | int |
| `T` | malha de temperaturas (linha $`i`$: $`y = ih`$; coluna $`j`$: $`x = jh`$) | °C | numpy array 2D |
| `erro`, `tol`, `max_iter` | maior variação da varredura, tolerância e limite de iterações | °C, °C, - | float, float, int |
| `max_res` | maior resíduo da equação de diferenças | °C | float |
| `ponto_x`, `ponto_y`, `i_p`, `j_p` | ponto de conferência (1,0 m; 0,5 m) e seu nó | m, - | float, int |
| `termos_da_serie` | número de termos ímpares da série de Fourier | - | int |

**Saídas.** Console (iterações, erro final, resíduo e temperatura no ponto) e `outputs/temperaturas_h<h>.txt`, com a malha inteira, incluindo as bordas.

**Resultados e validação.** A referência é a solução exata da equação de Laplace por série de Fourier, somando as soluções com uma borda aquecida de cada vez (superposição), calculada no próprio programa (`temperatura_analitica`):

| $`h`$ (m) | Iterações | Resíduo máximo | $`T(1{,}0;\ 0{,}5)`$ (°C) | Diferença para a exata (°C) |
|---|---|---|---|---|
| 0,25 | 43 | $`1{,}3\times10^{-6}`$ | 28,0097 | +0,2654 |
| 0,125 | 159 | $`1{,}9\times10^{-6}`$ | 27,8159 | +0,0716 |
| 0,0625 | 580 | $`2{,}0\times10^{-6}`$ | 27,7625 | +0,0182 |

A temperatura exata no ponto é 27,7442 °C. A diferença cai cerca de 4 vezes cada vez que $`h`$ cai à metade (razões 3,7 e 3,9), que é a **ordem 2** esperada para a diferença centrada. O número de iterações cresce cerca de 4 vezes, o comportamento conhecido do Gauss-Seidel sem relaxação.

---

## Bibliografia específica

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Bairstow, razão áurea, interpolação quadrática, Gauss-Seidel e equação de Laplace.)
- GONTIJO, Rafael Gabler. *Notas de aula do curso de Cálculo Numérico Aplicado*. Brasília: Universidade de Brasília, 2026. (Fractais de Bairstow.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Condução bidimensional e solução por séries.)
