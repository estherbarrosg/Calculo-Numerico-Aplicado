# Fortran 04 - Regressão por Mínimos Quadrados: Reta e Exponencial Linearizada

> Uma única rotina genérica de regressão linear, usada em dois problemas: uma reta "de verdade" (caso A) e um modelo exponencial transformado em reta por logaritmo (caso B).

## 1. Resumo operacional

- **Caso A (ensaio de um transformador).** Mediu-se a potência térmica perdida $`Q`$ para várias diferenças de temperatura $`\Delta T`$ (arquivo `inputs/ensaio.dat`). Pela lei de Newton do resfriamento, $`Q = hA\,\Delta T`$: a inclinação da reta ajustada é o produto $`hA`$.
- **Caso B (resfriamento de um motor).** Mediu-se $`T(t)`$ a cada 2 min (arquivo `inputs/medicoes.dat`, com $`T_\infty = 25`$ °C). O modelo $`T = T_\infty + \theta_0 e^{-kt}`$ não é uma reta, mas $`\ln(T - T_\infty) = \ln\theta_0 - k\,t`$ é.

## 2. Fundamentação matemática

A reta $`y = a_0 + a_1 x`$ de mínimos quadrados minimiza $`S_r = \sum_i (y_i - a_0 - a_1 x_i)^2`$. Igualando a zero as derivadas em relação a $`a_0`$ e $`a_1`$ (equações normais):

```math
a_1 = \frac{n\sum x_i y_i - \sum x_i \sum y_i}{n\sum x_i^2 - \left(\sum x_i\right)^2}, \qquad
a_0 = \frac{\sum y_i - a_1 \sum x_i}{n}, \qquad
r^2 = 1 - \frac{S_r}{S_t},\quad S_t = \sum_i (y_i - \bar y)^2
```

No caso B, aplica-se a mesma fórmula a $`(t_i,\ z_i = \ln(T_i - T_\infty))`$ e desfaz-se a transformação: $`k = -a_1`$ e $`\theta_0 = e^{a_0}`$. O ajuste passa a minimizar o erro em $`\ln\theta`$ (erro relativo), e não em $`T`$.

## 3. Algoritmo implementado

1. Ler os dados com `open(..., status='old')`, um `read` por linha dentro do laço, `close` fora.
2. `regressao_linear(np, x, y, a0, a1, r2)`: zera os acumuladores **fora** do laço, soma **dentro** e calcula $`a_1`$, $`a_0`$ e $`\bar y`$ **depois**; um segundo laço calcula $`S_t`$ e $`S_r`$, que precisam de $`\bar y`$, $`a_0`$ e $`a_1`$ prontos.
3. Caso B: linearizar ($`z_i = \ln(T_i - T_\infty)`$; `log` em Fortran é o logaritmo natural), chamar a mesma rotina e desfazer a transformação.
4. Gravar 101 pontos de cada curva ajustada para os gráficos.

Como `a0` e `a1` são reaproveitados no caso B, o valor de $`hA`$ do caso A é guardado antes em `ha`.

## 4. Organização da pasta

```
04_Regressao_Minimos_Quadrados/
├── README.md                    Este arquivo
├── regressao.f90                Programa principal (Fortran 90)
├── graficos.py                  Figura a partir das saídas (Python + matplotlib)
├── inputs/
│   ├── ensaio.dat               Caso A: dT [K] e Q [W] (8 linhas)
│   └── medicoes.dat             Caso B: t [min] e T [°C] (11 linhas)
└── outputs/
    ├── resultados.txt           Coeficientes, r², tabelas de resíduos
    ├── ajuste_linear.dat        dT [K], Q ajustado [W]
    ├── ajuste_exponencial.dat   t [min], T ajustada [°C]
    └── ajustes.png              Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `na`, `nb` | número de pontos dos casos A (8) e B (11) | - | `integer, parameter` |
| `tinf` | temperatura ambiente do caso B | °C | `real*8, parameter` |
| `dtm(i)`, `qm(i)` | $`\Delta T`$ e $`Q`$ medidos (caso A) | K, W | `real*8`, vetor(8) |
| `tm(i)`, `temp(i)` | tempo e temperatura medidos (caso B) | min, °C | `real*8`, vetor(11) |
| `z(i)` | $`\ln(T_i - T_\infty)`$ | - | `real*8`, vetor(11) |
| `a0`, `a1`, `r2` | coeficientes da reta e $`r^2`$ | conforme o caso | `real*8` |
| `ha` | $`hA`$ = inclinação do caso A | W/K | `real*8` |
| `k`, `theta0` | constante de resfriamento e excesso inicial ajustados | 1/min, °C | `real*8` |
| `x` | abscissa das curvas gravadas | K ou min | `real*8` |
| `sx`, `sy`, `sxx`, `sxy` | $`\sum x`$, $`\sum y`$, $`\sum x^2`$, $`\sum xy`$ (na sub-rotina) | - | `real*8` |
| `ym`, `st`, `sr` | $`\bar y`$, $`S_t`$, $`S_r`$ (na sub-rotina) | - | `real*8` |
| `regressao_linear` | reta de mínimos quadrados para qualquer conjunto $`(x_i, y_i)`$ | - | sub-rotina |

## 6. Dependências e bibliotecas

- `regressao.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`log`, `exp`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** `inputs/ensaio.dat` e `inputs/medicoes.dat`, com dois números por linha, separados por espaço, sem cabeçalho. O programa abre os arquivos com `status='old'`: se eles não estiverem em `inputs/`, a execução para com a mensagem `Cannot open file ... No such file or directory`.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, $`hA`$ e $`k`$.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/04_Regressao_Minimos_Quadrados
gfortran -Wall regressao.f90 -o regressao
./regressao                    # Windows (PowerShell): .\regressao.exe
python graficos.py             # gera outputs/ajustes.png
```

## 9. Resultados

- **Caso A:** $`a_0 = 8{,}6071`$ W, $`hA = a_1 = 29{,}9268`$ W/K e $`r^2 = 0{,}999275`$.
- **Caso B:** $`k = 0{,}059855`$ 1/min, $`\theta_0 = 155{,}0321`$ °C e $`r^2 = 0{,}999188`$ (em $`\ln`$). Pelo modelo, o motor chega a 40 °C em 39,02 min.

![Dados e curvas ajustadas](outputs/ajustes.png)

Os resíduos do caso A alternam de sinal, sem tendência, sinal de que a reta é um modelo adequado. O $`a_0 \neq 0`$ (a teoria diria $`Q = 0`$ em $`\Delta T = 0`$) aparece porque a reta não é forçada a passar pela origem e absorve parte do erro de medição.

## 10. Validação metodológica

| Grandeza | Programa | Conferência independente (Python, `numpy.polyfit`) |
|---|---|---|
| Caso A: $`a_0`$ / $`a_1 = hA`$ | 8,6071 W / 29,9268 W/K | 8,6071 / 29,9268 |
| Caso A: $`r^2`$ | 0,999275 | 0,999275 |
| Caso B: $`k`$ / $`\theta_0`$ | 0,059855 1/min / 155,0321 °C | 0,059855 / 155,0321 |
| Caso B: $`r^2`$ (em $`\ln`$) | 0,999188 | 0,999188 |

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Regressão por mínimos quadrados: regressão linear e linearização de relações não lineares.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Lei de Newton do resfriamento e método da capacitância global.)
