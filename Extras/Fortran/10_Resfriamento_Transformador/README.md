# Fortran 10 - Resfriamento de um Transformador (Regressão + RK4 + Trapézio/Simpson)

> Problema integrador: três métodos trabalhando juntos, cada um numa rotina própria, e cada etapa alimentando a seguinte. Reúne o que as pastas [04](../04_Regressao_Minimos_Quadrados/), [06](../06_Integracao_Trapezio_Simpson/) e [07](../07_Euler_RK4_Resfriamento/) fazem separadamente.

## 1. Resumo operacional

Um transformador a óleo ($`mc = 45\,000`$ J/K) é desligado a $`T_0 = 95`$ °C num pátio a $`T_\infty = 25`$ °C.

1. **Regressão.** Um ensaio anterior (`inputs/ensaio.dat`) mediu a potência perdida $`Q`$ para várias diferenças $`\Delta T`$. A inclinação da reta ajustada é $`hA`$.
2. **RK4.** Com $`k = hA/(mc)`$, resolve-se $`dT/dt = -k(T - T_\infty)`$ de 0 a 60 min com $`h = 1`$ min, guardando $`T`$ num vetor.
3. **Integração.** Com os valores guardados: energia liberada $`E = \int hA\,(T - T_\infty)\,dt`$ (trapézio e Simpson) e temperatura média $`\bar T = \frac{1}{60}\int T\,dt`$.

## 2. Fundamentação matemática

```math
mc\,\frac{dT}{dt} = -hA\,(T - T_\infty) \;\Rightarrow\; \frac{dT}{dt} = -k\,(T - T_\infty), \quad k = \frac{hA}{mc}\ [\text{s}^{-1}] = \frac{60\,hA}{mc}\ [\text{min}^{-1}]
```

**Conferência de energia.** Toda a energia que sai do óleo é $`E = mc\,(T_0 - T_{60})`$. Integrar $`hA(T - T_\infty)`$ no tempo tem de dar o mesmo valor: o trapézio (ordem 2) se aproxima dele, e o Simpson (ordem 4) praticamente coincide.

**Unidades.** $`Q`$ está em W = J/s, então a integral usa o passo em segundos (`hs = h*60`), para $`E`$ sair em J.

## 3. Algoritmo implementado

| Rotina | Papel |
|---|---|
| `regressao_linear(np, x, y, a0, a1, r2)` | reta de mínimos quadrados |
| `f(temp)` | lado direito da EDO |
| `passo_rk4(y, dt)` | um passo do RK4 |
| `trapezio(n, dx, v)`, `simpson(n, dx, v)` | integrais a partir de um vetor $`v_0, \dots, v_n`$ |

O programa principal só lê os dados, chama as rotinas na ordem e escreve o relatório. A condição inicial `tt(0) = t0` fica **fora** do laço; `tt(i)` é calculado a partir de `tt(i-1)` **dentro** dele.

## 4. Organização da pasta

```
10_Resfriamento_Transformador/
├── README.md               Este arquivo
├── transformador.f90       Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
├── inputs/
│   └── ensaio.dat          dT [K] e Q [W] do ensaio (8 linhas)
└── outputs/
    ├── resultados.txt      Regressão, RK4, energias e temperatura média
    ├── resfriamento.dat    t [min], T RK4 [°C], T exata [°C]
    └── resfriamento.png    Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `nd`, `n` | pontos do ensaio e passos no tempo | - | `integer, parameter` |
| `mc`, `tinf`, `t0`, `h` | capacidade térmica, ambiente, temperatura inicial e passo | J/K, °C, °C, min | `real*8, parameter` |
| `dtm(i)`, `qm(i)` | $`\Delta T`$ e $`Q`$ do ensaio | K, W | `real*8`, vetor(8) |
| `a0`, `ha`, `r2` | intercepto, inclinação ($`hA`$) e $`r^2`$ | W, W/K, - | `real*8` |
| `k` | constante de resfriamento | 1/min | `real*8` |
| `tt(i)` | temperatura nos instantes $`t_i = i\,h`$ | °C | `real*8`, vetor(0:60) |
| `q(i)` | potência perdida $`hA(T_i - T_\infty)`$ | W | `real*8`, vetor(0:60) |
| `hs` | passo em segundos | s | `real*8` |
| `etrap`, `esimp`, `ebal` | energia por trapézio, Simpson e balanço | J | `real*8` |
| `tmed`, `tex` | temperatura média na primeira hora e exata em 60 min | °C | `real*8` |

## 6. Dependências e bibliotecas

- `transformador.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`exp`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entrada:** `inputs/ensaio.dat`, com $`\Delta T`$ e $`Q`$ por linha, sem cabeçalho (8 linhas, aberto com `status='old'`).
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, $`hA`$, $`T(60\ \text{min})`$ e a energia por Simpson.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/10_Resfriamento_Transformador
gfortran -Wall transformador.f90 -o transformador
./transformador                # Windows (PowerShell): .\transformador.exe
python graficos.py             # gera outputs/resfriamento.png
```

## 9. Resultados

$`hA = 29{,}9268`$ W/K ($`r^2 = 0{,}999275`$), $`k = 0{,}039902`$ 1/min, $`T(60\ \text{min}) = 31{,}39`$ °C. Na primeira hora, o transformador libera 2,86 MJ, e a temperatura média é de 51,57 °C.

![Resfriamento do transformador](outputs/resfriamento.png)

A média (51,57 °C) é bem menor que $`(T_0 + T_{60})/2 \approx 63{,}2`$ °C porque a queda exponencial é rápida no início: o transformador passa mais tempo perto da temperatura final do que da inicial.

## 10. Validação metodológica

| Grandeza | Programa | Referência |
|---|---|---|
| $`hA`$ / $`r^2`$ | 29,9268 W/K / 0,999275 | `numpy.polyfit`: 29,9268 / 0,999275 |
| $`T(60\ \text{min})`$ | 31,387561 °C | exata: 31,387560 °C |
| $`E`$ trapézio | 2 862 939,64 J | balanço $`mc\,\Delta T`$: 2 862 559,77 J |
| $`E`$ Simpson | 2 862 559,88 J | balanço: 2 862 559,77 J |
| $`\bar T`$ (Simpson) | 51,5700 °C | exata $`T_\infty + \theta_0(1 - e^{-60k})/(60k)`$: 51,5700 °C |

O trapézio superestima a energia em cerca de 380 J, porque $`Q(t)`$ é convexa e as retas ficam acima da curva. O Simpson erra só 0,1 J, que é praticamente o erro do próprio RK4.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Regressão por mínimos quadrados, integração numérica e métodos de Runge-Kutta.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Método da capacitância global.)
