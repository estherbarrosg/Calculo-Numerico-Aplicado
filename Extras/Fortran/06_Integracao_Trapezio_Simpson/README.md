# Fortran 06 - Integração Numérica: Regras do Trapézio e de Simpson 1/3

> Funções genéricas que recebem os valores $`f_0, \dots, f_n`$ num vetor e o passo $`h`$. Assim, servem tanto para uma função conhecida (parte A, validação) quanto para dados medidos (parte B, aplicação).

## 1. Resumo operacional

- **Parte A.** $`\int_0^\pi \sin x\,dx = 2`$ com $`n = 4, 8, 16, 32`$ intervalos: mede o erro e a ordem de cada regra.
- **Parte B.** Energia gerada por um painel solar num dia, $`E = \int P\,dt`$, a partir de 13 medições horárias (`inputs/painel.dat`, das 6 h às 18 h). O programa lê o arquivo sem saber de antemão quantas linhas ele tem.

## 2. Fundamentação matemática

Com $`h = (b-a)/n`$ e $`x_i = a + i h`$ ($`n`$ = número de **intervalos**, $`n+1`$ pontos):

```math
T_n = \frac{h}{2}\left[f_0 + 2\sum_{i=1}^{n-1} f_i + f_n\right], \qquad
S_n = \frac{h}{3}\left[f_0 + 4\sum_{i\ \text{ímpar}} f_i + 2\sum_{\substack{i\ \text{par}\\0<i<n}} f_i + f_n\right] \quad (n\ \text{par})
```

O trapézio troca $`f`$ por retas (erro $`\propto h^2`$). O Simpson 1/3 troca $`f`$ por uma parábola a cada dois intervalos (erro $`\propto h^4`$, exato para cúbicas), e por isso exige $`n`$ par. Dobrando $`n`$, o erro cai por $`2^2 = 4`$ no trapézio e por $`2^4 = 16`$ no Simpson.

## 3. Algoritmo implementado

- `trapezio(n, dx, v)`: extremos com peso 1 **antes** do laço, pontos internos com peso 2 **dentro**, fator $`h/2`$ **depois**, uma vez.
- `simpson(n, dx, v)`: um laço de passo 2 nos índices ímpares (peso 4) e outro nos pares internos (peso 2), com o fator $`h/3`$ no fim. O programa principal testa `mod(n,2)` antes de chamar o Simpson.
- Leitura de tamanho desconhecido: `do` sem contador, `read(10,*,iostat=ios)`, `exit` quando `ios /= 0` (fim do arquivo) e proteção contra passar do tamanho dos vetores; `n = m - 1` converte pontos em intervalos.

## 4. Organização da pasta

```
06_Integracao_Trapezio_Simpson/
├── README.md               Este arquivo
├── integracao.f90          Programa principal (Fortran 90)
├── graficos.py             Figura a partir das saídas (Python + matplotlib)
├── inputs/
│   └── painel.dat          hora [h] e potência [W] do painel (13 linhas)
└── outputs/
    ├── resultados.txt      Tabelas das partes A e B
    ├── refinamento.dat     h, erro do trapézio, erro do Simpson (parte A)
    └── integracao.png      Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `nmax` | tamanho máximo dos vetores | - | `integer, parameter` |
| `fv(i)` | $`\sin(x_i)`$ na parte A | - | `real*8`, vetor(0:200) |
| `tp(i)`, `pp(i)` | hora e potência medidas (parte B) | h, W | `real*8`, vetor(0:200) |
| `n`, `m` | número de intervalos e de pontos lidos | - | `integer` |
| `h` | passo entre pontos | rad (A), h (B) | `real*8` |
| `it(k)`, `is(k)` | trapézio e Simpson para cada $`n`$ da parte A | - | `real*8`, vetor(4) |
| `ios` | código de leitura (0 = ok, negativo = fim do arquivo) | - | `integer` |
| `trapezio(n, dx, v)`, `simpson(n, dx, v)` | regras compostas sobre um vetor $`v_0, \dots, v_n`$ | unidade de $`v`$ × unidade de $`dx`$ | funções `real*8` |

## 6. Dependências e bibliotecas

- `integracao.f90`: compilador Fortran 90 (testado com o `gfortran`). Só funções intrínsecas (`sin`, `atan`, `mod`).
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entrada:** `inputs/painel.dat`, com hora e potência por linha, sem cabeçalho e igualmente espaçadas no tempo. Pode ter qualquer número de linhas (até 201).
- **Saídas:** os arquivos de `outputs/` listados na seção 4.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/06_Integracao_Trapezio_Simpson
gfortran -Wall integracao.f90 -o integracao
./integracao                   # Windows (PowerShell): .\integracao.exe
python graficos.py             # gera outputs/integracao.png
```

## 9. Resultados

Parte B: 13 pontos, 12 intervalos, $`h = 1`$ h; $`E_{trap} = 2281{,}00`$ Wh e $`E_{Simpson} = 2296{,}47`$ Wh $`\approx 8{,}27`$ MJ. Com dados medidos não há valor exato: a diferença de cerca de 0,7 % entre as regras indica a incerteza da integração.

![Erro x passo e energia do painel](outputs/integracao.png)

## 10. Validação metodológica

| $`n`$ | Trapézio | erro | Simpson | erro |
|---|---|---|---|---|
| 4 | 1,8961188979 | $`-1{,}04\times10^{-1}`$ | 2,0045597550 | $`4{,}56\times10^{-3}`$ |
| 8 | 1,9742316019 | $`-2{,}58\times10^{-2}`$ | 2,0002691699 | $`2{,}69\times10^{-4}`$ |
| 16 | 1,9935703438 | $`-6{,}43\times10^{-3}`$ | 2,0000165910 | $`1{,}66\times10^{-5}`$ |
| 32 | 1,9983933610 | $`-1{,}61\times10^{-3}`$ | 2,0000010334 | $`1{,}03\times10^{-6}`$ |

- **Solução exata:** as razões entre erros consecutivos são 4,03, 4,01 e 4,00 (trapézio, ordem 2) e 16,9, 16,2 e 16,1 (Simpson, ordem 4), como a teoria prevê. No gráfico log-log (painel a), as retas têm inclinação 2 e 4.
- **Teste de robustez:** apagando a última linha de `painel.dat` (11 intervalos), o programa recusa o Simpson, e o trapézio cai exatamente $`\tfrac12(79{,}2 + 0)\cdot 1 = 39{,}6`$ Wh, a área do último trapézio.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Fórmulas de integração de Newton-Cotes: regra do trapézio e regras de Simpson.)
