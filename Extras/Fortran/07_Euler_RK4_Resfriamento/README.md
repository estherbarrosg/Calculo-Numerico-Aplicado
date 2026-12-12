# Fortran 07 - Euler x Runge-Kutta de 4ª Ordem: Resfriamento de Newton

> Complementa o [PPC 1](../../../PPC_01_Sedimentacao_Esfera_RK4/) (RK4 em Python) com uma EDO de solução exata conhecida, o que permite medir a **ordem observada** dos dois métodos.

## 1. Resumo operacional

Um corpo a $`T_0 = 105`$ °C esfria num ambiente a $`T_\infty = 25`$ °C:

```math
\frac{dT}{dt} = -k\,(T - T_\infty), \quad k = 0{,}04\ \text{s}^{-1}, \qquad T(t) = T_\infty + (T_0 - T_\infty)\,e^{-kt}.
```

O programa integra até $`t = 50`$ s com $`h = 10;\ 5;\ 2{,}5;\ 1{,}25`$ s, por Euler e por RK4, e compara com a solução exata.

## 2. Fundamentação matemática

**Euler:** $`y_{i+1} = y_i + h\,f(y_i)`$. Usa só a inclinação do início do passo; erro global $`\propto h`$.

**RK4:** quatro inclinações por passo, todas a partir do mesmo $`y_i`$:

```math
\begin{aligned}
k_1 &= f(y_i), & k_2 &= f\!\left(y_i + \tfrac{h}{2}k_1\right), & k_3 &= f\!\left(y_i + \tfrac{h}{2}k_2\right), & k_4 &= f(y_i + h\,k_3),\\
y_{i+1} &= y_i + \tfrac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right).
\end{aligned}
```

Os pesos $`1, 2, 2, 1`$ divididos por 6 são os pesos de Simpson aplicados à inclinação. Erro global $`\propto h^4`$.

**Ordem observada.** Se erro $`\approx C h^p`$, então $`p = \log_2[\text{erro}(h)/\text{erro}(h/2)]`$.

## 3. Algoritmo implementado

- `f(temp)`: lado direito da EDO, o único trecho que muda de um problema para outro.
- `passo_euler(y, dt)` e `passo_rk4(y, dt)`: devolvem o valor no fim de um passo.
- Programa principal: para cada $`h`$, `n = nint(tf/h)` (arredonda em vez de truncar); condição inicial **fora** do laço no tempo; `t = i*h`, sem acumular arredondamento; erro em $`t = 50`$ s; no fim, ordem observada entre passos consecutivos. As curvas com $`h = 5`$ s vão para `outputs/curvas_h5.dat`.

## 4. Organização da pasta

```
07_Euler_RK4_Resfriamento/
├── README.md               Este arquivo
├── rk4_resfriamento.f90    Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt      Erros para cada passo e ordem observada
    ├── curvas_h5.dat       t [s], T Euler, T RK4, T exata [°C] com h = 5 s
    └── euler_rk4.png       Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `k`, `tinf`, `t0`, `tf` | constante de resfriamento, ambiente, temperatura inicial e instante final | 1/s, °C, °C, s | `real*8, parameter` |
| `nh` | quantidade de passos testados | - | `integer, parameter` |
| `h`, `hs(j)` | passo atual e lista de passos testados | s | `real*8`, `real*8` vetor(4) |
| `n` | número de passos até `tf` | - | `integer` |
| `te`, `tr`, `tex` | temperatura por Euler, por RK4 e exata | °C | `real*8` |
| `t` | instante $`t_i = i\,h`$ | s | `real*8` |
| `erre(j)`, `errr(j)` | erros de Euler e do RK4 em $`t = 50`$ s | °C | `real*8`, vetor(4) |
| `k1`...`k4` | inclinações do RK4 (locais ao passo) | °C/s | `real*8` |
| `f`, `passo_euler`, `passo_rk4` | EDO e passos dos métodos | °C/s, °C, °C | funções `real*8` |

## 6. Dependências e bibliotecas

- `rk4_resfriamento.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`exp`, `log`, `nint`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os parâmetros estão no início do programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, os erros com $`h = 5`$ s.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/07_Euler_RK4_Resfriamento
gfortran -Wall rk4_resfriamento.f90 -o rk4_resfriamento
./rk4_resfriamento             # Windows (PowerShell): .\rk4_resfriamento.exe
python graficos.py             # gera outputs/euler_rk4.png
```

## 9. Resultados

Solução exata: $`T(50\ \text{s}) = 35{,}826823`$ °C.

| $`h`$ [s] | passos | erro Euler [°C] | erro RK4 [°C] |
|---|---|---|---|
| 10 | 5 | $`-4{,}6060`$ | $`6{,}46\times10^{-3}`$ |
| 5 | 10 | $`-2{,}2369`$ | $`3{,}41\times10^{-4}`$ |
| 2,5 | 20 | $`-1{,}1007`$ | $`1{,}96\times10^{-5}`$ |
| 1,25 | 40 | $`-0{,}5459`$ | $`1{,}18\times10^{-6}`$ |

![Euler, RK4 e solução exata](outputs/euler_rk4.png)

Com 40 avaliações de $`f`$ ($`h = 5`$ s, 10 passos de 4 avaliações), o RK4 erra $`3\times10^{-4}`$ °C. O Euler, com as mesmas 40 avaliações ($`h = 1{,}25`$ s), ainda erra 0,55 °C. O Euler sempre resfria demais, porque usa a inclinação do início do passo, que é a mais íngreme.

## 10. Validação metodológica

- **Solução exata:** ordem observada de 1,04, 1,02 e 1,01 no Euler, e de 4,24, 4,12 e 4,06 no RK4, tendendo a 1 e a 4, como a teoria prevê.
- **Consistência com o PPC 1:** a ordem do RK4 coincide com a do [PPC 1](../../../PPC_01_Sedimentacao_Esfera_RK4/) (4,01), obtida em Python para outra EDO.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Métodos de passo único: Euler e Runge-Kutta.)
