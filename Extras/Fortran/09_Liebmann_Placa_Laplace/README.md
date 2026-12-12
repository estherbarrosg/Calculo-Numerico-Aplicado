# Fortran 09 - Equação de Laplace numa Placa pelo Método de Liebmann (Dirichlet e Neumann)

> O [PPC surpresa](../../../PPC_Surpresa_Gauss_Seidel_Placa/) resolve a placa por Gauss-Seidel, em Python. Aqui o método ganha os dois ingredientes que faltavam: a **sobre-relaxação** ($`\lambda > 1`$), que acelera a convergência, e uma borda **isolada** (condição de Neumann).

## 1. Resumo operacional

Uma placa quadrada de 1 m de lado, sem geração de calor, tem o topo a 100 °C e a base e a lateral esquerda a 0 °C. A lateral direita é tratada de dois jeitos:

- **Caso 1 (Dirichlet):** temperatura imposta, 0 °C;
- **Caso 2 (Neumann):** borda isolada, sem fluxo de calor ($`\partial T/\partial x = 0`$).

O programa calcula a temperatura em regime permanente numa malha de 21 × 21 nós pelo método de Liebmann, para quatro valores do fator de relaxação $`\lambda`$, e compara quantas iterações cada um precisa.

## 2. Fundamentação matemática

**Equação de Laplace.** Em regime permanente e sem geração, $`\dfrac{\partial^2 T}{\partial x^2} + \dfrac{\partial^2 T}{\partial y^2} = 0`$. Com diferenças finitas centradas e o mesmo espaçamento nas duas direções, cada nó interior é a **média dos quatro vizinhos**:

```math
T_{i,j} = \frac{T_{i+1,j} + T_{i-1,j} + T_{i,j+1} + T_{i,j-1}}{4}.
```

**Liebmann (Gauss-Seidel com sobre-relaxação).** A malha é varrida nó a nó, e cada valor novo já é usado pelos vizinhos seguintes (Gauss-Seidel). O valor novo é misturado com o antigo:

```math
T_{i,j}^{novo} = \lambda\,\bar T_{i,j} + (1 - \lambda)\,T_{i,j}^{antigo}, \qquad 1 \le \lambda < 2,
```

em que $`\bar T_{i,j}`$ é a média dos vizinhos. Com $`\lambda = 1`$ é o Gauss-Seidel puro. Com $`\lambda > 1`$, cada correção é "exagerada" na direção certa, o que acelera a convergência. Para a placa quadrada com contorno de Dirichlet, o valor ótimo teórico é $`\lambda^* = 2/[1 + \sin(\pi/n)] \approx 1{,}729`$ para $`n = 20`$.

**Condição de Neumann pelo nó fantasma.** Na borda isolada, $`\partial T/\partial x = 0`$. A diferença centrada $`(T_{n+1,j} - T_{n-1,j})/(2\Delta x) = 0`$ cria um nó "fantasma" fora da placa, com $`T_{n+1,j} = T_{n-1,j}`$. A equação do nó da borda fica:

```math
T_{n,j} = \frac{2\,T_{n-1,j} + T_{n,j+1} + T_{n,j-1}}{4}.
```

**Critério de parada.** A varredura para quando a maior variação de um nó entre duas varreduras fica abaixo de $`10^{-6}`$ °C.

## 3. Algoritmo implementado

Sub-rotina `resolver(caso, lambda, iteracoes)`:

1. Chute inicial de 0 °C em toda a placa e topo a 100 °C.
2. Repete as varreduras: para cada linha $`j = 1, \dots, n-1`$, atualiza os nós interiores $`i = 1, \dots, n-1`$ com a média relaxada; no caso 2, atualiza também o nó da borda direita $`i = n`$ com a fórmula do nó fantasma. Guarda a maior variação da varredura (zerada antes de cada varredura).
3. Para quando a maior variação < $`10^{-6}`$ °C (ou depois de 20 000 varreduras).

O programa principal chama `resolver` para cada caso e para $`\lambda = 1{,}0;\ 1{,}5;\ \lambda^*;\ 1{,}9`$, e grava a malha de cada caso com `gravar_malha`.

## 4. Organização da pasta

```
09_Liebmann_Placa_Laplace/
├── README.md               Este arquivo
├── liebmann.f90            Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt      Iterações e temperaturas para cada caso e cada lambda
    ├── placa_dirichlet.dat x [m], y [m], T [°C] do caso 1 (21 x 21 nós)
    ├── placa_neumann.dat   x [m], y [m], T [°C] do caso 2
    └── placa.png           Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n` | intervalos por lado (21 × 21 nós) | - | `integer, parameter` |
| `lado` | lado da placa | m | `real*8, parameter` |
| `t_topo`, `t_frio` | temperatura do topo e das bordas frias | °C | `real*8, parameter` |
| `tolerancia`, `max_iteracoes` | critério de parada e limite de varreduras | °C, - | `real*8`/`integer, parameter` |
| `temperatura(i,j)` | $`T_{i,j}`$ no nó $`(x_i, y_j)`$ | °C | `real*8`, matriz (0:20, 0:20) |
| `lambdas(k)` | fatores de relaxação testados | - | `real*8`, vetor(4) |
| `iteracoes`, `contador` | número de varreduras até convergir | - | `integer` |
| `caso`, `caso_contorno` | 1 = Dirichlet, 2 = Neumann na borda direita | - | `integer` |
| `media` | média dos 4 vizinhos $`\bar T_{i,j}`$ | °C | `real*8` |
| `valor_novo`, `variacao`, `maior_variacao` | valor relaxado, variação do nó e maior variação da varredura | °C | `real*8` |
| `resolver`, `gravar_malha` | método de Liebmann e gravação da malha | - | sub-rotinas |

## 6. Dependências e bibliotecas

- `liebmann.f90`: compilador Fortran 90 (testado com o `gfortran`). Nenhuma biblioteca externa. A opção `-O2` deixa o programa mais rápido, mas não é obrigatória.
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; malha, contornos e $`\lambda`$ estão no início do programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Os arquivos `.dat` têm uma linha em branco entre as fileiras de $`y`$, o formato que o Gnuplot usa em `splot`.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/09_Liebmann_Placa_Laplace
gfortran -O2 -Wall liebmann.f90 -o liebmann
./liebmann                     # Windows (PowerShell): .\liebmann.exe
python graficos.py             # gera outputs/placa.png
```

## 9. Resultados

| Caso | $`\lambda`$ | Iterações | $`T`$ no centro [°C] | $`T`$ na borda direita, meia altura [°C] |
|---|---|---|---|---|
| 1 (Dirichlet) | 1,0 | 563 | 24,999960 | 0 (imposta) |
| 1 (Dirichlet) | 1,5 | 198 | 24,999989 | 0 (imposta) |
| 1 (Dirichlet) | **1,729** ($`\lambda^*`$) | **72** | 24,999999 | 0 (imposta) |
| 1 (Dirichlet) | 1,9 | 181 | 25,000000 | 0 (imposta) |
| 2 (Neumann) | 1,0 | 896 | 36,397598 | 44,488023 |
| 2 (Neumann) | 1,5 | 316 | 36,397630 | 44,488068 |
| 2 (Neumann) | **1,729** | **137** | 36,397640 | 44,488081 |
| 2 (Neumann) | 1,9 | 182 | 36,397647 | 44,488087 |

- Com o $`\lambda`$ ótimo, o caso 1 converge **7,8 vezes mais rápido** que o Gauss-Seidel puro (72 contra 563 varreduras). Passar do ótimo ($`\lambda = 1{,}9`$) volta a piorar.
- Isolar a borda direita deixa a placa mais quente: o calor que entra pelo topo não sai mais por esse lado. O centro passa de 25 °C para 36,4 °C, e a borda isolada fica a 44,5 °C na meia altura.

![Isotermas da placa nos dois casos](outputs/placa.png)

No caso 2, as isotermas chegam **perpendiculares** à borda direita, a marca de uma borda isolada: não há gradiente de temperatura (nem fluxo de calor) atravessando-a.

## 10. Validação metodológica

- **Solução direta do mesmo sistema discreto.** Montando as equações dos nós como um sistema linear e resolvendo com `numpy.linalg.solve`, a maior diferença para o resultado do Liebmann é de $`8{,}7\times10^{-7}`$ °C (caso 1) e $`1{,}0\times10^{-6}`$ °C (caso 2), do tamanho da tolerância.
- **Simetria (caso 1).** Somando as quatro rotações do problema (cada lado a 100 °C uma vez), toda a placa fica a 100 °C. Então, no centro, cada uma contribui com exatamente 25 °C, tanto na equação contínua quanto na discreta. O programa dá 25,000000 °C.
- **Solução contínua por série de Fourier (caso 2).** A borda isolada equivale a uma placa de largura 2 m com as duas laterais a 0 °C (o "espelho" da metade). A série dá 36,4057 °C no centro e 44,5115 °C na borda. A malha de 21 × 21 nós dá 36,3976 e 44,4881 °C: diferenças de 0,008 e 0,023 °C, o erro de discretização $`O(\Delta x^2)`$ da malha.
- **Critério de parada.** Com $`\lambda = 1`$, a convergência é lenta, e o erro real (36,397598 contra 36,397647 °C) é maior que a tolerância de $`10^{-6}`$ °C. O critério mede a **variação** entre varreduras, não o erro. Quando cada varredura muda pouco porque o método é lento, o erro que falta pode ser bem maior que a variação.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Equações diferenciais parciais elípticas: equação de Laplace, método de Liebmann, sobre-relaxação e condições de contorno de Neumann.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Condução bidimensional em regime permanente: solução analítica por séries e método das diferenças finitas.)
