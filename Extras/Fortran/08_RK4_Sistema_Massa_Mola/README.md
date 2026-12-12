# Fortran 08 - Runge-Kutta de 4ª Ordem para Sistemas de EDOs: Oscilador Massa-Mola-Amortecedor

> O [PPC 1](../../../PPC_01_Sedimentacao_Esfera_RK4/) e a [pasta 07](../07_Euler_RK4_Resfriamento/) aplicam o RK4 a **uma** EDO. Aqui o mesmo método resolve um **sistema** de EDOs: uma EDO de 2ª ordem escrita como duas de 1ª ordem. É o sistema massa-mola-amortecedor cujo polinômio característico aparece no [PPC 2](../../../PPC_02_Bairstow_Fractal/).

## 1. Resumo operacional

Uma massa $`m = 1`$ kg, presa a uma mola ($`k = 4`$ N/m) e a um amortecedor ($`c = 0{,}4`$ N·s/m), é solta do repouso com deslocamento $`x_0 = 0{,}05`$ m:

```math
m\,\ddot x + c\,\dot x + k\,x = 0, \qquad x(0) = x_0, \quad \dot x(0) = 0.
```

O programa integra o movimento de 0 a 10 s pelo RK4, grava a trajetória e a energia mecânica, compara com a solução exata e mede a ordem observada do método com passos de 0,4 a 0,05 s.

## 2. Fundamentação matemática

**De uma EDO de 2ª ordem para um sistema de 1ª ordem.** Com $`y_1 = x`$ (posição) e $`y_2 = v = \dot x`$ (velocidade):

```math
\frac{d}{dt}\begin{bmatrix} y_1 \\ y_2 \end{bmatrix} = \begin{bmatrix} y_2 \\ -(c\,y_2 + k\,y_1)/m \end{bmatrix} = \mathbf{F}(\mathbf{y}).
```

**RK4 para sistemas.** As fórmulas são as mesmas do caso escalar, aplicadas ao **vetor** $`\mathbf{y}`$; cada inclinação tem uma componente por equação, e todas partem do mesmo $`\mathbf{y}_i`$:

```math
\mathbf{k}_1 = \mathbf{F}(\mathbf{y}_i),\quad
\mathbf{k}_2 = \mathbf{F}\!\left(\mathbf{y}_i + \tfrac{h}{2}\mathbf{k}_1\right),\quad
\mathbf{k}_3 = \mathbf{F}\!\left(\mathbf{y}_i + \tfrac{h}{2}\mathbf{k}_2\right),\quad
\mathbf{k}_4 = \mathbf{F}(\mathbf{y}_i + h\,\mathbf{k}_3),
```

```math
\mathbf{y}_{i+1} = \mathbf{y}_i + \tfrac{h}{6}\left(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4\right).
```

**Solução exata (subamortecido, $`c^2 < 4mk`$).** Com $`\omega_n = \sqrt{k/m} = 2`$ rad/s, $`\zeta = c/(2\sqrt{km}) = 0{,}1`$ e $`\omega_d = \omega_n\sqrt{1 - \zeta^2} = 1{,}98997`$ rad/s:

```math
x(t) = x_0\,e^{-\zeta\omega_n t}\left[\cos(\omega_d t) + \frac{\zeta\omega_n}{\omega_d}\sin(\omega_d t)\right].
```

**Energia.** $`E = \tfrac12 m v^2 + \tfrac12 k x^2`$ diminui com o tempo, porque o amortecedor dissipa potência $`c\,v^2`$.

## 3. Algoritmo implementado

O modelo físico e o método ficam em rotinas separadas:

- `derivadas(y, dy)`: o lado direito $`\mathbf{F}(\mathbf{y})`$. É o **único** trecho que muda de um problema para outro.
- `passo_rk4(y, h)`: avança $`\mathbf{y}`$ um passo. Serve para qualquer sistema com `n_equacoes` equações, porque só chama `derivadas`. Usa um vetor auxiliar `y_provisorio` para os pontos onde cada inclinação é medida, sem alterar `y` antes do fim do passo.

Programa principal: (1) trajetória com $`h = 0{,}1`$ s, gravando $`t`$, $`x`$, $`v`$, $`x_{exato}`$ e $`E`$; $`n`$ de passos por `nint(tf/h)`, e o instante calculado como `i*passo`, sem acumular arredondamento; (2) estudo de convergência com $`h = 0{,}4;\ 0{,}2;\ 0{,}1;\ 0{,}05`$ s, com a ordem observada $`p = \log_2[\text{erro}(h)/\text{erro}(h/2)]`$.

## 4. Organização da pasta

```
08_RK4_Sistema_Massa_Mola/
├── README.md               Este arquivo
├── rk4_massa_mola.f90      Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt      Parâmetros, x(10 s), energia e estudo de convergência
    ├── trajetoria.dat      t [s], x [m], v [m/s], x exato [m], energia [J]
    └── oscilador.png       Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n_equacoes` | número de EDOs de 1ª ordem (2) | - | `integer, parameter` |
| `massa`, `amortecimento`, `rigidez` | $`m`$, $`c`$, $`k`$ | kg, N·s/m, N/m | `real*8, parameter` |
| `x_inicial` | $`x_0`$ | m | `real*8, parameter` |
| `tempo_final`, `passo_base` | instante final e passo da trajetória gravada | s | `real*8, parameter` |
| `estado(1)`, `estado(2)` | $`y_1 = x`$ e $`y_2 = v`$ | m, m/s | `real*8`, vetor(2) |
| `passo`, `tempo`, `n_passos` | $`h`$, $`t`$ e número de passos | s, s, - | `real*8`, `real*8`, `integer` |
| `omega_n`, `zeta`, `omega_d` | $`\omega_n`$, $`\zeta`$, $`\omega_d`$ | rad/s, -, rad/s | `real*8` |
| `energia_inicial`, `energia` | energia mecânica no início e no fim | J | `real*8` |
| `x_final` | $`x(10\ \text{s})`$ da trajetória | m | `real*8` |
| `erro(j)` | $`\lvert x_{RK4} - x_{exato}\rvert`$ em 10 s para cada passo | m | `real*8`, vetor(4) |
| `k1`...`k4`, `y_provisorio` | inclinações e ponto provisório (em `passo_rk4`) | m/s e m/s², m e m/s | `real*8`, vetor(2) |
| `derivadas`, `passo_rk4` | modelo físico e passo do método | - | sub-rotinas |
| `x_exato(t)`, `energia_mecanica(y)` | solução exata e energia | m, J | funções `real*8` |

## 6. Dependências e bibliotecas

- `rk4_massa_mola.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`sqrt`, `exp`, `cos`, `sin`, `atan`, `log`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os parâmetros estão no início do programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, $`x(10\ \text{s})`$ pelo RK4 e o exato.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/08_RK4_Sistema_Massa_Mola
gfortran -Wall rk4_massa_mola.f90 -o rk4_massa_mola
./rk4_massa_mola               # Windows (PowerShell): .\rk4_massa_mola.exe
python graficos.py             # gera outputs/oscilador.png
```

## 9. Resultados

Com $`h = 0{,}1`$ s: $`x(10\ \text{s}) = 0{,}0039575697`$ m pelo RK4, contra $`0{,}0039558012`$ m exato. A energia cai de $`5{,}0\times10^{-3}`$ J para $`1{,}01\times10^{-4}`$ J (2 % da inicial). O período amortecido é $`T_d = 2\pi/\omega_d = 3{,}157`$ s.

![Oscilação, retrato de fase e energia](outputs/oscilador.png)

O retrato de fase (painel b) é uma espiral que converge para a origem, a posição de repouso. A energia (painel c) cai em "degraus": a dissipação $`c\,v^2`$ é máxima quando a massa passa pelo equilíbrio, com velocidade máxima, e nula nos extremos do movimento, com $`v = 0`$.

## 10. Validação metodológica

| $`h`$ [s] | passos | erro em $`x(10\ \text{s})`$ [m] | ordem observada |
|---|---|---|---|
| 0,4 | 25 | $`3{,}35\times10^{-4}`$ | - |
| 0,2 | 50 | $`2{,}69\times10^{-5}`$ | 3,64 |
| 0,1 | 100 | $`1{,}77\times10^{-6}`$ | 3,93 |
| 0,05 | 200 | $`1{,}12\times10^{-7}`$ | 3,98 |

- **Solução exata:** a ordem observada tende a 4, como a teoria do RK4 prevê. Com $`h`$ grande (0,4 s, cerca de 8 passos por período), a ordem ainda não chegou a 4.
- **Conferência independente:** um RK4 escrito separadamente em Python, com os mesmos parâmetros, dá os mesmos erros até o último algarismo impresso.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Métodos de Runge-Kutta e sistemas de equações diferenciais ordinárias.)
- RAO, Singiresu S. *Vibrações mecânicas*. 4. ed. São Paulo: Pearson Prentice Hall, 2008. (Vibração livre amortecida de um grau de liberdade.)
