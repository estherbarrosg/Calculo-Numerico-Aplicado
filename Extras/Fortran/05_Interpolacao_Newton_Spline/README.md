# Fortran 05 - Interpolação: Polinômio de Newton e Spline Cúbica Natural

> Diferente da regressão ([pasta 04](../04_Regressao_Minimos_Quadrados/)), a interpolação passa **exatamente** pelos pontos dados. Dois programas: o polinômio de Newton (um polinômio para todos os pontos) e a spline cúbica (um polinômio de grau 3 por intervalo, emendados com suavidade).

## 1. Resumo operacional

- **`newton_diferencas.f90`:** estima $`\ln 2`$ conhecendo só $`\ln x`$ em $`x = 1, 4, 6, 5`$, com polinômios de Newton de grau 1, 2 e 3, e compara com o valor exato $`\ln 2 = 0{,}693147`$.
- **`spline_cubica.f90`:** monta a spline cúbica natural que passa por $`(3;\ 2{,}5)`$, $`(4{,}5;\ 1)`$, $`(7;\ 2{,}5)`$ e $`(9;\ 0{,}5)`$, avalia $`s(5)`$ e confere a continuidade da derivada nas emendas.

## 2. Fundamentação matemática

**Polinômio de Newton.** Com as diferenças divididas $`f[x_1] = f(x_1)`$, $`f[x_1, x_2] = \dfrac{f(x_2) - f(x_1)}{x_2 - x_1}`$ e, em geral,

```math
f[x_i, \dots, x_{i+j}] = \frac{f[x_{i+1}, \dots, x_{i+j}] - f[x_i, \dots, x_{i+j-1}]}{x_{i+j} - x_i},
```

o polinômio de grau $`g`$ que passa pelos $`g+1`$ primeiros pontos é

```math
p_g(x) = f[x_1] + f[x_1,x_2](x - x_1) + f[x_1,x_2,x_3](x - x_1)(x - x_2) + \dots
```

Subir um grau só **acrescenta** um termo, sem refazer os anteriores, e os pontos não precisam estar em ordem.

**Spline cúbica natural.** Em cada intervalo $`[x_k, x_{k+1}]`$, de largura $`h_k`$, a spline é um polinômio de grau 3. Valor, derivada primeira e derivada segunda são contínuos nas emendas; "natural" quer dizer $`s''= 0`$ nas pontas. Com as derivadas segundas $`M_i = s''(x_i)`$ como incógnitas, a continuidade de $`s'`$ em cada nó interior dá

```math
h_{i-1} M_{i-1} + 2\,(h_{i-1} + h_i)\,M_i + h_i M_{i+1} = 6\left[\frac{y_{i+1} - y_i}{h_i} - \frac{y_i - y_{i-1}}{h_{i-1}}\right],
```

um **sistema tridiagonal**, resolvido pelo algoritmo de Thomas (o mesmo do [PPC 3](../../../PPC_03_Conducao_Transiente_UO2/)). Com os $`M_i`$:

```math
s(x) = \frac{M_k (x_{k+1} - x)^3 + M_{k+1}(x - x_k)^3}{6h_k}
     + \left(\frac{y_k}{h_k} - \frac{M_k h_k}{6}\right)(x_{k+1} - x)
     + \left(\frac{y_{k+1}}{h_k} - \frac{M_{k+1} h_k}{6}\right)(x - x_k).
```

## 3. Algoritmo implementado

**Newton.** (1) Coluna 1 da tabela com $`\ln x_i`$; (2) colunas $`j = 2, \dots, n`$ com a fórmula das diferenças divididas; (3) a função `polinomio_newton(g, x)` usa a primeira linha da tabela e acumula o produto $`(x - x_1)(x - x_2)\cdots`$ termo a termo. A mesma função dá as estimativas de $`\ln 2`$ e as curvas do gráfico.

**Spline.** (1) Larguras $`h_k`$; (2) sistema tridiagonal para $`M_1, \dots, M_{n-1}`$ e Thomas; (3) $`M_0 = M_n = 0`$; (4) `intervalo_de(x)` localiza o intervalo, `spline(x)` avalia $`s`$, e `derivada_spline(k, x)` avalia $`s'`$ pelo intervalo $`k`$; (5) verificação: $`s(x_i) = y_i`$ e $`s'`$ igual pelos dois lados de cada nó interior.

## 4. Organização da pasta

```
05_Interpolacao_Newton_Spline/
├── README.md                     Este arquivo
├── newton_diferencas.f90         Polinômio interpolador de Newton (Fortran 90)
├── spline_cubica.f90             Spline cúbica natural com algoritmo de Thomas (Fortran 90)
├── graficos.py                   Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados_newton.txt     Tabela de diferenças divididas e estimativas de ln 2
    ├── curvas_newton.dat         x, ln x, p1(x), p2(x), p3(x)
    ├── resultados_spline.txt     M_i, s(5) e verificação de continuidade
    ├── curva_spline.dat          x, s(x)
    └── interpolacao.png          Figura da seção 9
```

## 5. Dicionário de variáveis

**`newton_diferencas.f90`**

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n_pontos` | número de pontos tabelados | - | `integer, parameter` |
| `x_estimado` | onde estimar $`f`$ ($`x = 2`$) | - | `real*8, parameter` |
| `x_tabela(i)` | abscissas $`x_i`$ | - | `real*8`, vetor(4) |
| `diferencas(i,j)` | tabela de diferenças divididas (coluna $`j`$ = ordem $`j-1`$) | - | `real*8`, matriz 4×4 |
| `estimativa`, `valor_exato`, `erro_relativo` | $`p_g(2)`$, $`\ln 2`$ e erro | -, -, % | `real*8` |
| `grau` | grau do polinômio | - | `integer` |
| `polinomio_newton(g, x)` | $`p_g(x)`$ | - | função `real*8` |
| `produto` | $`(x - x_1)\cdots(x - x_k)`$ (na função) | - | `real*8` |

**`spline_cubica.f90`**

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n_intervalos` | número de intervalos (pontos de 0 a 3) | - | `integer, parameter` |
| `x_no(i)`, `y_no(i)` | pontos dados | - | `real*8`, vetor(0:3) |
| `largura(k)` | $`h_k = x_{k+1} - x_k`$ | - | `real*8`, vetor(0:2) |
| `derivada2(i)` | $`M_i = s''(x_i)`$ | - | `real*8`, vetor(0:3) |
| `sub`, `diag`, `sup`, `direito` | diagonais e lado direito do sistema tridiagonal | - | `real*8`, vetor(2) |
| `incognitas(i)` | solução do sistema ($`M_1`$, $`M_2`$) | - | `real*8`, vetor(2) |
| `derivada_esquerda`, `derivada_direita` | $`s'(x_i)`$ pelos dois intervalos vizinhos | - | `real*8` |
| `intervalo_de(x)`, `spline(x)`, `derivada_spline(k, x)` | localização, $`s(x)`$ e $`s'(x)`$ | - | funções |
| `thomas(m, a, b, c, d, x)` | algoritmo de Thomas | - | sub-rotina |

## 6. Dependências e bibliotecas

- Programas `.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`log`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os pontos estão no início de cada programa.
- **Saídas:** os arquivos de `outputs/` listados na seção 4.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/05_Interpolacao_Newton_Spline
gfortran -Wall newton_diferencas.f90 -o newton_diferencas
./newton_diferencas            # Windows (PowerShell): .\newton_diferencas.exe
gfortran -Wall spline_cubica.f90 -o spline_cubica
./spline_cubica                # Windows (PowerShell): .\spline_cubica.exe
python graficos.py             # gera outputs/interpolacao.png (precisa dos dois programas)
```

## 9. Resultados

**Newton.** Tabela de diferenças divididas (a primeira linha dá os coeficientes $`b_0, \dots, b_3`$):

| $`i`$ | ordem 0 | ordem 1 | ordem 2 | ordem 3 |
|---|---|---|---|---|
| 1 | 0,00000000 | 0,46209812 | −0,05187311 | 0,00786553 |
| 2 | 1,38629436 | 0,20273255 | −0,02041100 | |
| 3 | 1,79175947 | 0,18232156 | | |
| 4 | 1,60943791 | | | |

| Grau | $`p(2)`$ | Erro relativo |
|---|---|---|
| 1 | 0,46209812 | 33,3 % |
| 2 | 0,56584435 | 18,4 % |
| 3 | 0,62876858 | 9,3 % |

**Spline.** $`M_0 = 0`$, $`M_1 = 1{,}67908745`$, $`M_2 = -1{,}53307985`$ e $`M_3 = 0`$, e $`s(5) = 1{,}10288973`$.

![Polinômios de Newton e spline cúbica](outputs/interpolacao.png)

O erro em $`\ln 2`$ cai mais ou menos pela metade a cada grau, mas continua grande, porque $`x = 2`$ fica longe dos pontos 4, 5 e 6, e $`\ln x`$ tem curvatura forte perto de $`x = 1`$. A spline passa pelos quatro pontos e é suave em todo o intervalo, com a derivada primeira e a segunda contínuas nas emendas.

## 10. Validação metodológica

- **Newton:** `numpy.polyfit` com grau 1, 2 e 3 pelos mesmos pontos dá os mesmos $`p(2)`$ (0,46209812; 0,56584435; 0,62876858), porque o polinômio interpolador é único, qualquer que seja a forma de escrevê-lo. O valor de grau 3 coincide com o exemplo de Chapra e Canale (0,6287686, erro de 9,3 %).
- **Spline:** o sistema 2×2 resolvido de forma independente com `numpy.linalg.solve` dá os mesmos $`M_1`$ e $`M_2`$, e $`s(5) = 1{,}102890`$ é o valor do exemplo de Chapra e Canale.
- **Verificação interna** (em `resultados_spline.txt`): $`s(x_i) - y_i`$ fica abaixo de $`5\times10^{-16}`$ em todos os nós, e $`s'`$ é igual pelos dois lados das emendas: $`-0{,}16045627`$ em $`x = 4{,}5`$ e $`0{,}02205323`$ em $`x = 7`$.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Interpolação: polinômios de Newton por diferenças divididas e splines cúbicas.)
